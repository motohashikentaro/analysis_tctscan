"""Optional unchanged real-TRC conversion regression; requires original CSV/TRC."""
import csv,hashlib,json,subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
ARTIFACTS=Path(tempfile.mkdtemp(prefix="conversion_reference_",dir=ROOT/"build"))
REPORT={"checks":[],"skipped":[]}

def check_conversion():
    import ROOT as root

    original_run = "scan_20261021_154341"
    csv_source = ROOT / "data" / (original_run + ".csv")
    trace_source = ROOT / "data" / (original_run + "_2dYX")
    required = [csv_source] + [trace_source / f"C{channel}--scan--{event:05d}.trc"
                              for event in (25, 84) for channel in range(1, 5)]
    missing = [str(path.relative_to(ROOT)) for path in required if not path.is_file()]
    if missing:
        REPORT["skipped"].append({"conversion": "original CSV/TRC inputs unavailable", "missing": missing})
        print("SKIP real TRC conversion: original CSV/TRC inputs unavailable", flush=True)
        return

    fixture = ARTIFACTS / "conversion"
    fixture.mkdir()
    base = fixture / "scan_fixture"
    traces = fixture / "scan_fixture_2dYX"
    traces.mkdir()
    with csv_source.open(newline="") as source:
        table = list(csv.reader(source))
    header = next(row for row in table if row and row[0] == "index")
    wanted = [row for row in table if row and row[0] in {"25", "84"}]
    assert len(wanted) == 2
    with base.with_suffix(".csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(header)
        writer.writerows(wanted)
    for event in (25, 84):
        for channel in range(1, 5):
            name = f"C{channel}--scan--{event:05d}.trc"
            (traces / name).symlink_to((ROOT / "data" / (original_run + "_2dYX") / name).resolve())
    converted = fixture / "converted.root"
    result = subprocess.run([str(ROOT / "bin/trc_to_root"), str(base), str(converted)], text=True, capture_output=True)
    (fixture / "conversion.log").write_text(result.stdout + result.stderr)
    assert result.returncode == 0, result.stderr
    original = root.TFile.Open(str(ROOT / "data" / (original_run + ".root")))
    rebuilt = root.TFile.Open(str(converted))
    original_wave = original.Get("waveforms")
    rebuilt_wave = rebuilt.Get("waveforms")
    original_info = original.Get("scan_info")
    rebuilt_info = rebuilt.Get("scan_info")
    assert rebuilt_info.GetEntries() == 2 and rebuilt_wave.GetEntries() == 4000
    raw_samples = 0
    for position, event in enumerate((25, 84)):
        original_info.GetEntry(event)
        rebuilt_info.GetEntry(position)
        for name in ("event_number", "x_um", "y_um", "z_um", "nsegments", "status", "stage_timestamp"):
            assert str(getattr(original_info, name)) == str(getattr(rebuilt_info, name)), name
        for name in ("nsamples", "gain_V_per_count", "vertical_offset_V", "dt_s", "comm_type", "nominal_bits", "scope_timestamp_bytes"):
            assert list(getattr(original_info, name)) == list(getattr(rebuilt_info, name)), name
        for segment in (0, 1, 999, 1000, 1999):
            original_wave.GetEntry(event * 2000 + segment)
            rebuilt_wave.GetEntry(position * 2000 + segment)
            for name in ("event_number", "segment_number", "x_um", "y_um", "z_um"):
                assert getattr(original_wave, name) == getattr(rebuilt_wave, name), name
            for name in ("dt_s", "t0_s", "trigger_elapsed_s", "clipped", "nsamples"):
                assert list(getattr(original_wave, name)) == list(getattr(rebuilt_wave, name)), name
            for channel in range(1, 5):
                for prefix in ("raw_c", "voltage_c"):
                    actual = list(getattr(rebuilt_wave, prefix + str(channel)))
                    assert actual == list(getattr(original_wave, prefix + str(channel))), prefix
                    raw_samples += len(actual)
    rebuilt.Close()
    original.Close()
    assert not converted.with_suffix(".root.partial").exists()
    REPORT["checks"].append({"conversion": "2 positions, 4000 shots, raw/voltage/timing/scaling metadata", "compared_samples": raw_samples})


if __name__=="__main__":
    check_conversion()
    (ARTIFACTS/"report.json").write_text(json.dumps(REPORT,indent=2)+"\n")
