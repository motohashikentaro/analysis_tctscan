"""Migration checks: independent old kernels, strict Reader and feature-only entry points."""
from array import array
import copy
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import ROOT

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT/"tools"), str(PROJECT/"checks/position_resolution")]
from test_feature_root import fixture, extract
from feature_reader import FeatureReader
from feature_analysis_conditions import compose
from feature_analysis import calculate, quality, reconstruct, stats, summarize
from analyze_features import run_analysis, ids
import check_position as legacy


def data_with_heights(amplitude):
    amplitude = np.asarray(amplitude, dtype=float)
    shape = amplitude.shape
    return dict(peak_height_mv=amplitude, noise_mv=np.ones(shape), charge_8mv_mv_ns=np.maximum(amplitude-8, 0),
                feature_status=np.zeros(shape, dtype=int), cfd50_status=np.zeros(shape, dtype=int),
                cfd50_time_ns=np.full(shape, 52.), charge_status=np.where(amplitude > 8, 0, 2),
                clipped=np.zeros(shape, dtype=bool), peak_at_window_edge=np.zeros(shape, dtype=bool),
                fit_status=np.full(shape, 8), fit_chi2_ndf=np.full(shape, np.nan),
                tot_8mv_ns=np.ones(shape), tot_cfd50_ns=np.ones(shape))


class Migration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix="feature_analysis_test_", dir=PROJECT/"build")
        cls.path = Path(cls.temp.name)
        cls.raw = cls.path/"raw.root"
        cls.features = cls.path/"feature.root"
        fixture(cls.raw)
        extract(cls.raw, cls.features)
        registry = json.loads((PROJECT/"config/feature_analysis_conditions.json").read_text())
        registry["statistics"]["standard"]["min_valid"] = 2
        registry["plot"]["standard"].update(bins=8, dpi=55)
        cls.registry = cls.path/"recipes.json"
        cls.registry.write_text(json.dumps(registry))
        cls.geometry = cls.path/"geometry.json"
        cls.geometry.write_text(json.dumps(dict(run="raw", electrodes=[dict(channel=i+1, x_um=i*500, y_um=(i%2)*500) for i in range(4)])))

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def command(self, args, success=True):
        result = subprocess.run(args, cwd=PROJECT, text=True, capture_output=True)
        self.assertEqual(result.returncode == 0, success, result.stdout+result.stderr)
        return result

    def test_reader_interleaving_and_selection(self):
        with FeatureReader(self.features) as reader:
            batches = list(reader.batches())
            self.assertEqual([r["sample_id"] for r in batches], [42, 84])
            for batch in batches:
                np.testing.assert_equal(batch["event_ids"], [0, 1, 2])
                self.assertEqual(batch["peak_height_mv"].shape, (3, 4))
            self.assertEqual(len(list(reader.batches([84], [2]))[0]["event_ids"]), 1)
            for samples, events in (([99], None), ([42], [3]), ([42], [0, 0])):
                with self.assertRaises(ValueError): list(reader.batches(samples, events))
        self.assertEqual(ids("0,2:4"), [0, 2, 3, 4])
        for text in ("1,1", "3:1", "-1", "0,", "0:1000001"):
            with self.assertRaises(ValueError): ids(text)

    def test_reject_invalid_metadata(self):
        for case in ("schema", "condition", "units", "complete"):
            target = self.path/(case+".root")
            shutil.copy2(self.features, target)
            with ROOT.TFile(str(target), "UPDATE") as file:
                if case == "schema": ROOT.TParameter("int")("feature_schema_version", 99).Write("feature_schema_version", ROOT.TObject.kOverwrite)
                if case == "complete": ROOT.TParameter("int")("complete", 0).Write("complete", ROOT.TObject.kOverwrite)
                if case == "condition": ROOT.TNamed("feature_condition", "wrong").Write("feature_condition", ROOT.TObject.kOverwrite)
                if case == "units":
                    cfg = json.loads(str(file.Get("extraction_config").GetString()))
                    cfg["units"]["charge"] = "pC"
                    ROOT.TObjString(json.dumps(cfg)).Write("extraction_config", ROOT.TObject.kOverwrite)
            with self.assertRaises(ValueError): FeatureReader(target)
        with self.assertRaises(ValueError): FeatureReader(self.raw)

    def test_selection_boundary_and_leading_mean(self):
        c = compose()
        data = data_with_heights([[7.999, 100, 0, 0], [8, 100, 0, 0], [12, 100, 0, 0], [16, 100, 0, 0]])
        np.testing.assert_equal(quality(data, c["selection"])[:, 0] == "ok", [False, True, True, True])
        data["noise_mv"][:, 0] = 0
        np.testing.assert_equal(quality(data, c["selection"])[:, 0] == "ok", [False, True, True, True])
        data = data_with_heights([[100, 20, 10, 5], [10, 80, 10, 5]])
        data["cfd50_time_ns"][:, 0] = [52, 52.1]
        data["cfd50_time_ns"][:, 1] = [53, 53.1]
        result = calculate(data, c)
        self.assertEqual(result["leading"], 0)
        np.testing.assert_allclose(result["mean"], [55, 50, 10, 5])
        # Demonstrate intentional new definition: mean of peaks 10, peak of mean waveform 5.
        waves = np.array([[0, 10, 0], [0, 0, 10]])
        self.assertEqual(np.max(waves, axis=1).mean(), 10)
        self.assertEqual(np.max(waves.mean(axis=0)), 5)
        with self.assertRaises(ValueError): compose(selection="missing")
        registry = json.loads(self.registry.read_text())
        registry["plot"]["standard"]["not_implemented"] = True
        target = self.path/"unsupported_settings.json"; target.write_text(json.dumps(registry))
        with self.assertRaises(ValueError): compose(target)

    def test_default_geometry_json_and_run_identity(self):
        import feature_analysis_conditions as module
        directory = self.path/"config/electrodes"; directory.mkdir(parents=True)
        target = directory/"raw.json"; shutil.copy2(self.geometry, target)
        with patch.object(module, "PROJECT", self.path):
            pixels, info = module.load_geometry("raw")
            self.assertEqual(info["source"], str(target.resolve()))
            self.assertEqual(pixels.shape, (4, 2))
            with self.assertRaises(ValueError): module.load_geometry("wrong_run", target)

    def test_centroid_and_residual_statistics_match_old_kernel(self):
        rng = np.random.default_rng(20261209)
        data = data_with_heights(rng.uniform(0, 80, (200, 4)))
        data["noise_mv"][:] = rng.uniform(.5, 3, (200, 4))
        data["clipped"][::23, 1] = True
        data["peak_at_window_edge"][::19, 2] = True
        data["feature_status"][::31, 3] = 1
        data["charge_status"][::17, 1] = 4
        c = compose()
        for pixels in (np.array([[0., 0], [500, 0], [0, 500], [500, 500]]),
                       np.array([[0., 0], [500, 0], [np.nan, np.nan], [np.nan, np.nan]])):
            old_status = np.where((data["feature_status"] != 0) | data["clipped"] | data["peak_at_window_edge"], "invalid", "ok")
            old_charge = np.where(data["charge_status"] == 0, "ok", np.where(data["charge_status"] == 2, "below_threshold", "invalid"))
            old = legacy.reconstruct(dict(amplitude_mv=data["peak_height_mv"], noise_mv=data["noise_mv"],
                                          charge_mv_ns=data["charge_8mv_mv_ns"], status=old_status,
                                          charge_status=old_charge), pixels, 8, 5)
            new = reconstruct(data, pixels, c["selection"], c["reconstruction"])
            self.assertEqual(len(new), 9)
            for a, b in zip(old, new):
                np.testing.assert_equal(a["valid"], b["valid"])
                np.testing.assert_allclose(a["reco"], b["reco"], equal_nan=True, atol=1e-12)
                mask = b["valid"]
                for axis in (0, 1):
                    before = legacy.residual_stats(a["reco"][mask, axis]-123)
                    after = stats(b["reco"][mask, axis]-123)
                    if after["n"]:
                        self.assertAlmostEqual(before["bias_um"], after["mean"])
                        self.assertAlmostEqual(before["rms_um"], after["rms"])
                        if after["n"] > 1: self.assertAlmostEqual(before["stddev_um"], after["stddev"])

    def test_full_pipeline_without_raw_or_results_input(self):
        moved = self.path/"raw_unavailable.root"
        self.raw.rename(moved)
        try:
            output = self.path/"analysis_output"
            c = compose(self.registry, selection="all_events", reconstruction="centroid2")
            run_analysis(self.features, "xy_analysis", c, output_dir=output, geometry_path=self.geometry)
            self.assertTrue(list(output.glob("*.png")))
            self.assertEqual({p.name for p in output.iterdir() if not p.name.endswith(".png")}, {"PLOT.md", "CONDITIONS.md", ".internal"})
            self.assertFalse(list(output.rglob("*.csv")))
            self.assertFalse(list(output.rglob("*.root")))
            internal = output/".internal"
            self.assertEqual({p.name for p in internal.iterdir()}, {"conditions.json", "validation.json", "plot_descriptions.json", "COMPLETE"})
            validation = json.loads((internal/"validation.json").read_text())
            self.assertEqual(validation["events"], 6)
            self.assertEqual(validation["samples"], 2)
            self.assertEqual(validation["histogram_entries"]["height_distribution.png"], [6]*4)
            self.assertEqual(validation["histogram_entries"]["propagation_vs_x.png"], [6, 6, 0, 6, 6])
            self.assertEqual(validation["reconstruction"]["n2_A"]["valid"], 6)
            unchanged = (internal/"conditions.json").read_bytes()
            with self.assertRaises(FileExistsError): run_analysis(self.features, "xy_analysis", c, output_dir=output, geometry_path=self.geometry)
            self.assertEqual((internal/"conditions.json").read_bytes(), unchanged)
        finally:
            moved.rename(self.raw)

    def test_existing_commands_and_batch(self):
        q = ["--conditions-file", str(self.registry), "--selection", "all_events"]
        self.command([str(PROJECT/"bin/scan_amplitude"), str(self.features), "--output-dir", str(self.path/"bin_output"), *q])
        self.command([sys.executable, str(PROJECT/"checks/position_resolution/check_position.py"), str(self.features),
                      "--output-dir", str(self.path/"unconfigured"), *q])
        marker = json.loads((self.path/"unconfigured/.internal/COMPLETE").read_text())
        self.assertEqual(marker["status"], "geometry_not_configured")
        self.command([sys.executable, str(PROJECT/"tools/analyze_xy.py"), str(self.raw), "--tag", "reject_raw"], success=False)
        inputs = self.path/"inputs"; inputs.mkdir()
        shutil.copy2(self.features, inputs/"one.root")
        self.command([sys.executable, str(PROJECT/"tools/analyze_all_runs.py"), "--input-dir", str(inputs),
                      "--tag", "test", "--analyses", "position_resolution_check", "--results-dir", str(self.path/"batch_output"),
                      "--conditions-file", str(self.registry), "--selection", "all_events"])
        state = json.loads((self.path/"batch_output/all_runs/test/.internal/status.json").read_text())
        self.assertEqual(state["status"], "complete")
        self.assertEqual(state["tasks"][0]["calculation_status"], "geometry_not_configured")
        self.assertEqual(state["tasks"][0]["selection"], "all_events")
        self.assertIn("all_events", state["tasks"][0]["command"])
        shutil.copy2(self.features, inputs/"duplicate.root")
        result = self.command([sys.executable, str(PROJECT/"tools/analyze_all_runs.py"), "--input-dir", str(inputs),
                               "--tag", "duplicate", "--results-dir", str(self.path/"batch_output")], success=False)
        self.assertIn("Duplicate feature input", result.stderr)

    def test_independent_raw_comparison(self):
        self.command([str(PROJECT/"build/verify_feature_migration"), str(self.raw), str(self.features), str(self.path/"raw_comparison.json")])
        report = json.loads((self.path/"raw_comparison.json").read_text())
        self.assertEqual(report["result"], "passed")
        self.assertEqual(report["events"], 6)
        self.assertLessEqual(report["max_cfd_difference_ns"], 1e-12)

    def test_xy_z_and_diagnostic_entry_points(self):
        for mode in ("xy", "z"):
            raw = self.path/(mode+"_raw.root")
            feature = self.path/(mode+"_feature.root")
            fixture(raw, mode)
            extract(raw, feature)
            geometry = self.path/(mode+"_geometry.json")
            cfg = json.loads(self.geometry.read_text()); cfg["run"] = mode+"_raw"
            geometry.write_text(json.dumps(cfg))
            output = self.path/(mode+"_output")
            self.command([sys.executable, str(PROJECT/"tools/analyze_features.py"), str(feature),
                          "--analysis", "propagation_scan", "--output-dir", str(output),
                          "--conditions-file", str(self.registry)])
            self.assertTrue((output/("propagation_vs_y.png" if mode == "xy" else "propagation_vs_z.png")).is_file())
        electrodes = self.path/"bands.csv"
        electrodes.write_text("axis,center_um,width_um,role,channel,label\n"+"".join(f"X,{i*500},100,readout,{i+1},C{i+1}\n" for i in range(4)))
        for script, expected in (("plot_threshold_histograms.py", "electrode_distance_signed.png"),
                                 ("plot_electrode_voltage_overlay.py", "electrode_interval_voltage.png")):
            output = self.path/script.removesuffix(".py")
            self.command([sys.executable, str(PROJECT/"tools"/script), str(self.features), str(output),
                          "--electrodes", str(electrodes), "--channel", "1", "--conditions-file", str(self.registry)])
            self.assertTrue((output/expected).is_file())
        output = self.path/"geometry_plot"
        self.command([sys.executable, str(PROJECT/"tools/check_scan_geometry.py"), str(self.features),
                      "--output-dir", str(output), "--conditions-file", str(self.registry)])
        self.assertTrue((output/"sample_positions.png").is_file())

    def test_results_inputs_forbidden_and_future_condition_accepted(self):
        from feature_analysis_conditions import load_geometry
        directory = self.path/"results"; directory.mkdir()
        target = directory/"forbidden.root"; shutil.copy2(self.features, target)
        with self.assertRaises(ValueError): FeatureReader(target)
        cfg = directory/"geometry.json"; shutil.copy2(self.geometry, cfg)
        with self.assertRaises(ValueError): load_geometry("raw", cfg)
        target = self.path/"future.root"; shutil.copy2(self.features, target)
        with ROOT.TFile(str(target), "UPDATE") as file:
            metadata = json.loads(str(file.Get("extraction_config").GetString()))
            metadata.update(condition_name="future_v1", method="future_method")
            ROOT.TObjString(json.dumps(metadata)).Write("extraction_config", ROOT.TObject.kOverwrite)
            ROOT.TNamed("feature_condition", "future_v1").Write("feature_condition", ROOT.TObject.kOverwrite)
        with FeatureReader(target) as reader:
            self.assertEqual(len(list(reader.batches())), 2)


if __name__ == "__main__":
    unittest.main()
