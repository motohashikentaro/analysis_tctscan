"""Independent geometry/centroid checks and synthetic ROOT end-to-end test."""
import array
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_position as check


class PositionCheck(unittest.TestCase):
    def test_shared_threshold_boundary(self):
        quality = check.load_quality()
        batch = dict(amplitude_mv=np.array([[14., 4., 3., 2.], [15., 4., 3., 2.], [16., 4., 3., 2.]]),
                     noise_mv=np.ones((3, 4)), charge_mv_ns=np.ones((3, 4)),
                     status=np.full((3, 4), "ok"), charge_status=np.full((3, 4), "ok"))
        results = check.reconstruct(batch, np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]]),
                                    quality["min_amplitude_mv"], quality["min_snr"])
        for result in results:
            self.assertEqual(result["valid"].tolist(), [False, True, True])

    def test_disabled_signal_cuts_accept_weak_noisy_shots(self):
        batch = dict(amplitude_mv=np.array([[9., 4., 3., 2.]]),
                     noise_mv=np.full((1, 4), 100.), charge_mv_ns=np.ones((1, 4)),
                     status=np.full((1, 4), "ok"), charge_status=np.full((1, 4), "ok"))
        pixels = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        self.assertTrue(all(r["valid"][0] for r in check.reconstruct(batch, pixels, 0., 0.)))
        self.assertFalse(any(r["valid"][0] for r in check.reconstruct(batch, pixels, 15., 5.)))

    def test_y_scan_has_four_readouts_between_two_grounds(self):
        bands = check.load_electrode_bands("scan_20261022_112522")
        self.assertEqual([b["role"] for b in bands], ["ground"]+["readout"]*4+["ground"])
        self.assertEqual([b["channel"] for b in bands], [0, 4, 3, 2, 1, 0])
        candidates = [dict(x_um=np.nan, y_um=b["center_um"], channel_hint=1, channel_hint_ratio=2.)
                      for b in bands]
        check.classify_electrode_candidates(candidates, bands)
        self.assertEqual([c["readout_channel"] for c in candidates], [0, 4, 3, 2, 1, 0])
        self.assertEqual([c["electrode_label"] for c in candidates], ["GND", "C4", "C3", "C2", "C1", "GND"])
        self.assertTrue(np.isnan(candidates[0]["channel_hint_ratio"]))

    def test_1d_scatter_uses_individual_positions_and_population_masks(self):
        work = Path(tempfile.mkdtemp(prefix="scatter_validation_", dir=check.PROJECT/"build"))
        points = [dict(event_number=i, x_um=x, y_um=17.)
                  for i, x in enumerate((-100., 200., 500.))]
        summaries, events = [], []
        for n, weight in check.METHODS:
            for event in range(3):
                for population in ("method_valid", "common_9"):
                    summaries.append(dict(event_number=event, n_pixels=n, weight=weight,
                                          population=population,
                                          n_requested=2 if event == 0 else 1,
                                          n_valid=int(population == "method_valid" or event == 0),
                                          map_valid=int(event < (2 if population == "method_valid" else 1))))
                events.append(dict(event_number=event, n_pixels=n, weight=weight, valid=1,
                                   common_valid=int(event == 0), x_dut_um=(-80., 240., 490.)[event]))
            events.append(dict(event_number=0, n_pixels=n, weight=weight, valid=0,
                               common_valid=1, x_dut_um=999.))
        source = work/"reconstruction.csv"
        check.write_csv(source, events)

        def inspect(figure, path, **kwargs):
            expected = [[-100., -80.]] if path.name.startswith("common_9") else [[-100., -80.], [200., 240.]]
            self.assertEqual(len(figure.axes), 9)
            for ax in figure.axes:
                np.testing.assert_allclose(ax.collections[0].get_offsets(), expected)
                np.testing.assert_allclose(ax.lines[0].get_xdata(), ax.lines[0].get_ydata())
                self.assertLess(ax.get_ylim()[0], -100.)
                self.assertEqual(ax.get_xlabel(), "Stage X [um]")
                self.assertEqual(ax.get_ylabel(), "Reconstructed X [um]")
                if path.name.startswith("method_valid"):
                    self.assertIn("N = 3 / 4", ax.texts[0].get_text())
                    self.assertIn("Plotted: 2", ax.texts[0].get_text())
                else:
                    self.assertEqual(ax.texts[0].get_text(), "N = 1")

        with patch("matplotlib.figure.Figure.savefig", autospec=True, side_effect=inspect) as save:
            figures = check.plot_position_scatter(points, summaries, source, work)
        self.assertEqual(save.call_count, 2)
        self.assertEqual([p["n_events"] for f in figures for p in f["panels"]], [2]*9+[1]*9)
        self.assertEqual([p["n_successful"] for f in figures for p in f["panels"]], [3]*9+[1]*9)
        self.assertTrue(all(p["n_requested"] == 4 for f in figures for p in f["panels"]))
        points[1]["y_um"] = 18.
        self.assertEqual(check.plot_position_scatter(points, summaries, work/"missing.csv", work), [])

    def test_geometry_nonzero_origin_and_six_electrodes(self):
        rows = []
        centers = [(x, y) for x in (1275, 1775, 2275) for y in (-875, -375)]
        for x in np.arange(1150, 2401, 25):
            for y in np.arange(-1000, -249, 25):
                dark = any(abs(x-cx)<=50 and abs(y-cy)<=50 for cx, cy in centers)
                rows.append(dict(x_um=x, y_um=y, hit_fraction=0 if dark else 1, n_geometry=100,
                                 **{f"amplitude_c{c}_mv": c*10 for c in range(1, 5)}))
        pads, report = check.electrode_candidates(rows, 100, 500, .1, 20)
        self.assertEqual(len(pads), 6)  # Not a 2x2 sensor assumption.
        self.assertEqual({(p["x_um"], p["y_um"]) for p in pads}, set(centers))
        self.assertTrue(all(p["consistent"] for p in report["lattice_phase_intervals"].values()))
        self.assertEqual(report["scan_midpoint_um"], [1775, -625])

    def test_geometry_1d_and_unobserved_pads(self):
        rows = []
        for y in np.arange(1005, 2756, 50):
            dark = any(abs(y-c)<=50 for c in (1125, 1625, 2125, 2625))
            rows.append(dict(x_um=987, y_um=y, hit_fraction=0 if dark else 1, n_geometry=100,
                             **{f"amplitude_c{c}_mv": c*10 for c in range(1, 5)}))
        pads, report = check.electrode_candidates(rows, 100, 500, .1, 20)
        self.assertEqual(len(pads), 4)
        self.assertTrue(all(np.isnan(p["x_um"]) for p in pads))
        self.assertTrue(all(p["y_low_um"]<=c<=p["y_high_um"] for p, c in zip(pads, (1125, 1625, 2125, 2625))))
        for row in rows:
            row["hit_fraction"] = 1
        pads, report = check.electrode_candidates(rows, 100, 500, .1, 20)
        self.assertEqual(pads, [])

    def test_partial_illumination_is_separate_evidence(self):
        rows = []
        centers = [(x, y) for x in (1275, 1775, 2275) for y in (-875, -375)]
        for x in np.arange(1150, 2401, 25):
            for y in np.arange(-1000, -249, 25):
                response = 100.
                for cx, cy in centers:
                    if abs(x-cx)<=50 and abs(y-cy)<=50:
                        response = 25+.001*((x-cx)**2+(y-cy)**2)
                rows.append(dict(x_um=x, y_um=y, hit_fraction=1., n_geometry=100,
                                 **{f"amplitude_c{c}_mv": response for c in range(1, 5)}))
        pads, _ = check.electrode_candidates(rows, 100, 500, .1, 20)
        self.assertEqual(pads, [])
        pads, _ = check.electrode_candidates(rows, 100, 500, .1, 20, .6)
        self.assertEqual(len(pads), 6)
        self.assertEqual({(p["x_um"], p["y_um"]) for p in pads}, set(centers))
        self.assertTrue(all(p["evidence"] == "local_amplitude_minimum_approximate" for p in pads))

    def test_nine_centroids_quality_and_ties(self):
        pixels = np.array([[1200, -800], [1700, -800], [2200, -800], [2700, -800]])
        batch = dict(amplitude_mv=np.array([[50., 30, 20, 10], [50, 50, 20, 10]]),
                     noise_mv=np.ones((2, 4)), charge_mv_ns=np.array([[9., 1, 0, 0], [5., 5, 1, 0]]),
                     status=np.full((2, 4), "ok", dtype="U32"),
                     charge_status=np.array([["ok", "ok", "below_threshold", "below_threshold"], ["ok"]*4]))
        results = check.reconstruct(batch, pixels, 8, 5)
        self.assertEqual(len(results), 9)
        for r in results:
            n = r["n"]
            a = np.array([50., 30, 20, 10])[:n]
            w = a if r["weight"] == "A" else a*a if r["weight"] == "A2" else np.array([9., 1, 0, 0])[:n]
            np.testing.assert_allclose(r["reco"][0], (pixels[:n]*w[:, None]).sum(axis=0)/sum(w))
            self.assertTrue(r["valid"].all())
            self.assertEqual(r["selected"][1, 0], 1)
        batch["status"][0, 3] = "clipped"
        results = check.reconstruct(batch, pixels, 8, 5)
        self.assertTrue(all(r["valid"][0] for r in results if r["n"] < 4))
        self.assertTrue(all(not r["valid"][0] for r in results if r["n"] == 4))
        self.assertFalse(np.logical_and.reduce([r["valid"] for r in results])[0])
        stats = check.residual_stats(np.array([3., 5.]))
        self.assertAlmostEqual(stats["bias_um"], 4)
        self.assertAlmostEqual(stats["stddev_um"], np.sqrt(2))
        self.assertAlmostEqual(stats["rms_um"], np.sqrt(17))
        # A 1D scan can leave its perpendicular coordinate unresolved.
        pixels[:, 0] = 0
        pixels_1d = pixels.astype(float)
        pixels_1d[:, 0] = np.nan
        self.assertTrue(all(np.isnan(r["reco"][:, 0]).all()
                            for r in check.reconstruct(batch, pixels_1d, 8, 5)))

    def test_root_end_to_end(self):
        ROOT.gROOT.SetBatch(True)
        work = Path(tempfile.mkdtemp(prefix="position_validation_", dir=check.PROJECT/"build"))
        source = work/"fixture.root"
        f = ROOT.TFile(str(source), "CREATE")
        info = ROOT.TTree("scan_info", "points")
        wave = ROOT.TTree("waveforms", "shots")
        event, segment = array.array("q", [0]), array.array("i", [0])
        count = array.array("i", [24])
        xyz = [array.array("d", [0]) for _ in range(3)]
        ns = array.array("i", [121]*4)
        dt = array.array("d", [1e-10]*4)
        t0 = array.array("d", [47e-9]*4)
        clipped = array.array("b", [0]*4)
        voltage = [ROOT.std.vector("float")() for _ in range(4)]
        for tree in (info, wave):
            tree.Branch("event_number", event, "event_number/L")
            for name, a in zip(("x_um", "y_um", "z_um"), xyz):
                tree.Branch(name, a, name+"/D")
        info.Branch("nsegments", count, "nsegments/I")
        wave.Branch("segment_number", segment, "segment_number/I")
        for name, a, fmt in (("nsamples", ns, "I"), ("dt_s", dt, "D"), ("t0_s", t0, "D"), ("clipped", clipped, "O")):
            wave.Branch(name, a, name+"[4]/"+fmt)
        for c in range(4):
            wave.Branch("voltage_c"+str(c+1), voltage[c])
        for k, (x, y) in enumerate([(1100, 2100), (1200, 2100), (1100, 2200), (1200, 2200), (1100, 2300), (1200, 2300)]):
            event[0] = k*7+3
            xyz[0][0], xyz[1][0] = x, y
            info.Fill()
            for shot in range(24):
                segment[0] = shot
                for c in range(4):
                    clipped[c] = int(shot == 0 and c == 3)
                    voltage[c].clear()
                    amplitude = (.080, .060, .040, .010)[c]*(1+.01*(shot%3))
                    for i in range(121):
                        t = 47+.1*i
                        v = .02*c-amplitude*max(0., 1-abs(t-53))
                        if t <= 51:
                            v += .0001*(-1)**i
                        voltage[c].push_back(v)
                wave.Fill()
        info.Write(); wave.Write()
        ROOT.TNamed("source_trace_directory", "fixture_pixel_2dYX").Write()
        f.Close()
        pixels = work/"pixels.csv"
        # Deliberately irregular readout layout, not a 2x2 grid.
        pixels.write_text("channel,x_um,y_um\n1,1000,2000\n2,1500,2000\n3,2000,2000\n4,2000,2500\n")
        command = [sys.executable, str(check.HERE/"check_position.py"), '--legacy-raw', str(source), "--pixels", str(pixels), "--output-dir", str(work/"result")]
        proc = subprocess.run(command, text=True, capture_output=True)
        (work/"test.log").write_text(proc.stdout+proc.stderr)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual((work/"result/COMPLETE").read_text().strip(), "evaluated")
        conditions = json.loads((work/"result/conditions.json").read_text())
        self.assertEqual(conditions["quality_profile"], check.load_quality())
        self.assertEqual(conditions["extraction"]["quality_profile"], check.load_quality())
        self.assertEqual(conditions["extraction"]["threshold_mv"], check.load_quality()["charge_threshold_mv"])
        self.assertEqual(conditions["options"]["threshold_mv"], check.load_quality()["charge_threshold_mv"])
        self.assertEqual(conditions["options"]["min_amplitude_mv"], 15)
        with (work/"result/position_summary.csv").open() as stream:
            summary = list(csv.DictReader(stream))
        self.assertEqual(len(summary), 6*9*2)
        for r in summary:
            expected = 23 if r["population"] == "common_9" or r["n_pixels"] == "4" else 24
            self.assertEqual(int(r["n_valid"]), expected)
        with (work/"result/reconstruction.csv").open() as stream:
            shots = list(csv.DictReader(stream))
        self.assertEqual(len(shots), 6*24*9)
        r = next(r for r in shots if r["n_pixels"] == "2" and r["weight"] == "A" and r["segment_number"] == "1")
        # The alternating baseline fixture has 31 samples, so its actual mean
        # offset must be included in the analytic amplitude, not silently zeroed.
        baseline_shift_mv = .1/31
        a, b = 80*1.01+baseline_shift_mv, 60*1.01+baseline_shift_mv
        self.assertAlmostEqual(float(r["x_dut_um"]), (a*1000+b*1500)/(a+b), places=4)
        self.assertAlmostEqual(float(r["residual_x_um"]), float(r["x_dut_um"])-1100, places=8)
        self.assertTrue((work/"result/geometry_check.png").is_file())
        repeat = subprocess.run(command, text=True, capture_output=True)
        self.assertNotEqual(repeat.returncode, 0)
        self.assertIn("already exists", repeat.stderr)
        print("Validation artifacts:", work)


if __name__ == "__main__":
    unittest.main()
