"""End-to-end feature ROOT schema, metadata and event-preservation checks."""
from array import array
import json
import math
from pathlib import Path
import subprocess
import tempfile

import ROOT

PROJECT = Path(__file__).resolve().parents[1]
EXTRACTOR = PROJECT / "bin/extract_features"
ROOT.gROOT.SetBatch(True)


def fixture(path, mode="normal", heights=(100, 4, 0, 75), clipped_channel=3):
    with ROOT.TFile(str(path), "CREATE") as output:
        info = ROOT.TTree("scan_info", "Input measurement samples")
        waveforms = ROOT.TTree("waveforms", "Input events")
        sample_id, event_id = array("q", [0]), array("i", [0])
        count = array("i", [3])
        x, y, z = (array("d", [v]) for v in (0, 2, 3))
        for tree in (info, waveforms):
            tree.Branch("event_number", sample_id, "event_number/L")
            for name, value in (("x_um", x), ("y_um", y), ("z_um", z)):
                tree.Branch(name, value, name + "/D")
        info.Branch("nsegments", count, "nsegments/I")
        for identity in (42, 84):
            sample_id[0] = identity
            x[0] = 0 if mode == "z" else identity
            y[0] = identity*2 if mode == "xy" else 2
            z[0] = identity if mode == "z" else 3
            info.Fill()
        waveforms.Branch("segment_number", event_id, "segment_number/I")
        n_points = array("i", [121] * 4)
        dt, t0 = array("d", [1e-10] * 4), array("d", [47e-9] * 4)
        elapsed, clipped = array("d", [0] * 4), array("b", [0] * 4)
        for name, value, kind in (("nsamples", n_points, "I"), ("dt_s", dt, "D"),
                                   ("t0_s", t0, "D"), ("clipped", clipped, "O")):
            waveforms.Branch(name, value, f"{name}[4]/{kind}")
        if mode != "no_trigger":
            waveforms.Branch("trigger_elapsed_s", elapsed, "trigger_elapsed_s[4]/D")
        volts = [ROOT.std.vector("float")() for _ in range(4)]
        for ch in range(4):
            waveforms.Branch(f"voltage_c{ch+1}", volts[ch])
        ids = [(42, 2), (84, 0), (42, 0), (84, 2), (42, 1), (84, 1)]
        if mode == "duplicate":
            ids[-1] = (84, 0)
        for identity, event in ids:
            sample_id[0], event_id[0] = identity, event
            x[0] = 0 if mode == "z" else identity
            y[0] = identity*2 if mode == "xy" else 2
            z[0] = identity if mode == "z" else 3
            for ch, height in enumerate(heights):
                clipped[ch] = ch == clipped_channel
                elapsed[ch] = event * .01
                volts[ch].clear()
                for i in range(121):
                    t = 47 + i * .1
                    value = .13 - height * .001 * max(0, 1 - abs(t - 53))
                    if mode == "invalid_value" and ch == 0 and event == 0:
                        value = math.nan
                    volts[ch].push_back(value)
            waveforms.Fill()
        output.cd()
        info.Write()
        waveforms.Write()
        ROOT.TNamed("source_trace_directory", "fixture_2dXY").Write()
    return ids


def extract(source, target, *options, success=True):
    result = subprocess.run([str(EXTRACTOR), str(source), str(target), *map(str, options)],
                            text=True, capture_output=True)
    assert (result.returncode == 0) == success, result.stdout + result.stderr
    return result


def check_output(path, ids, all_events=True, trigger=True):
    with ROOT.TFile(str(path)) as output:
        assert not output.IsZombie() and output.Get("complete").GetVal() == 1
        config = json.loads(str(output.Get("extraction_config").GetString()))
        provenance = json.loads(str(output.Get("provenance").GetString()))
        assert output.Get("feature_schema_version").GetVal() == 2
        assert config["schema_version"] == 2
        assert str(output.Get("feature_condition").GetTitle()) == "linear_cfd50_v1"
        assert config["condition_name"] == "linear_cfd50_v1" and config["condition_version"] == 1
        assert config["method"] == "linear_interpolation"
        assert config["baseline_window_ns"] == [48, 51]
        assert config["signal_window_ns"] == [51.5, 56.5]
        assert config["charge_threshold_mv"] == 8 and config["cfd_fraction"] == .5
        assert config["channel_order"] == [1, 2, 3, 4]
        assert config["status_codes"]["3"] == "no_left_crossing"
        assert provenance["all_input_events"] == all_events
        assert provenance["trigger_elapsed_present"] == trigger
        assert len(provenance["source_sha256"]) == 64
        assert provenance["build"]["git_commit"]
        assert provenance["written_events"] == len(ids)
        tree = output.Get("features")
        assert tree.GetEntries() == len(ids)
        for branch in tree.GetListOfBranches():
            name = branch.GetName()
            if name not in {"sample_id", "event_id", "source_entry", "x_um", "y_um", "z_um"}:
                assert branch.GetLeaf(name).GetLenStatic() == 4, name
            assert name not in {"accepted", "pass_quality", "charge_fixed_mv_ns", "peak_index"}
        assert tree.GetLeaf("peak_time_ns").GetTypeName() == "Double_t"
        for entry, event in enumerate(tree):
            assert (event.sample_id, event.event_id) == ids[entry]
            assert event.source_entry == entry and event.x_um == event.sample_id
            assert list(event.feature_status) == [0] * 4
            assert list(event.fit_status) == [8] * 4
            assert list(event.fit_n_points) == [0] * 4 and list(event.fit_ndf) == [0] * 4
            assert all(math.isnan(v) for v in event.fit_chi2_ndf)
            assert all(math.isnan(v) for v in event.fit_residual_rms_mv)
            assert event.clipped[3] and event.charge_status[3] == 0
            assert event.peak_height_mv[1] < 8 and event.cfd50_status[1] == 0
            assert event.charge_status[1] == 2 and event.charge_8mv_mv_ns[1] == 0
            assert math.isnan(event.tot_8mv_ns[1])
            assert abs(event.charge_8mv_mv_ns[0] - 99.36) < 1e-4
            assert abs(event.tot_8mv_ns[0] - 1.84) < 1e-6
            assert abs(event.tot_cfd50_ns[0] - 1) < 1e-6
            assert abs(event.cfd50_voltage_mv[0] - event.peak_height_mv[0] / 2) < 1e-10
            assert math.isclose(event.charge_8mv_mv_ns[0], event.charge_above_threshold_mv_ns[0]
                                + event.charge_rectangle_mv_ns[0])
            if trigger:
                assert event.trigger_elapsed_s[0] == event.event_id * .01
            else:
                assert math.isnan(event.trigger_elapsed_s[0])
        samples = list(output.Get("samples"))
        assert len(samples) == 2
        assert sum(s.n_events_written for s in output.Get("samples")) == len(ids)


def main():
    with tempfile.TemporaryDirectory(prefix="feature_root_", dir=PROJECT / "build") as directory:
        d = Path(directory)
        ids = fixture(d / "input.root")
        extract(d / "input.root", d / "features.root")
        check_output(d / "features.root", ids)
        extract(d / "input.root", d / "named.root", "--condition", "linear_cfd50_v1")
        check_output(d / "named.root", ids)
        with ROOT.TFile(str(d / "features.root")) as first, ROOT.TFile(str(d / "named.root")) as second:
            def signature(tree):
                return sorted((b.GetName(), b.GetLeaf(b.GetName()).GetTypeName(),
                               b.GetLeaf(b.GetName()).GetLenStatic()) for b in tree.GetListOfBranches())
            assert signature(first.Get("features")) == signature(second.Get("features"))
            assert signature(first.Get("samples")) == signature(second.Get("samples"))
        for condition in ("template_fit_v1", "unknown"):
            result = extract(d / "input.root", d / "unavailable.root", "--condition", condition, success=False)
            assert ("reserved but not implemented" if condition == "template_fit_v1" else "Unknown feature condition") in result.stderr
            assert not (d / "unavailable.root").exists()
        extract(d / "input.root", d / "bad.root", "--condition", "linear_cfd50_v1",
                "--condition", "linear_cfd50_v1", success=False)
        assert not (d / "bad.root").exists()
        original = (d / "features.root").read_bytes()
        extract(d / "input.root", d / "features.root", success=False)
        assert (d / "features.root").read_bytes() == original
        extract(d / "input.root", d / "subset.root", "--max-events", 2, "--condition", "linear_cfd50_v1")
        check_output(d / "subset.root", ids[:2], all_events=False)
        for bad in ("-1", "0", "2x", "999999999999999999999"):
            extract(d / "input.root", d / "bad.root", "--max-events", bad, success=False)
            assert not (d / "bad.root").exists()
        fixture(d / "duplicate.root", "duplicate")
        extract(d / "duplicate.root", d / "bad.root", success=False)
        assert not (d / "bad.root").exists() and not list(d.glob("*.partial_*"))
        fixture(d / "no_trigger.root", "no_trigger")
        extract(d / "no_trigger.root", d / "no_trigger_features.root")
        check_output(d / "no_trigger_features.root", ids, trigger=False)
        fixture(d / "invalid.root", "invalid_value")
        extract(d / "invalid.root", d / "invalid_features.root")
        with ROOT.TFile(str(d / "invalid_features.root")) as output:
            tree = output.Get("features")
            assert tree.GetEntries() == 6
            for event in tree:
                if event.event_id == 0:
                    assert event.feature_status[0] == 1 and math.isnan(event.peak_height_mv[0])
    print("PASS feature ROOT: event identity/counts, JSON metadata, arrays, weak/clipped/invalid events, no overwrite")


if __name__ == "__main__":
    main()
