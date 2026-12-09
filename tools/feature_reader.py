"""Strict feature schema reader. Payload memory is bounded by one sample.

Only input identities are indexed (8 bytes per expected event). Raw ROOT files,
past analysis results and event CSVs are never opened by this reader.
"""
from array import array
import json
from pathlib import Path

import numpy as np
import ROOT

SCALARS = dict(sample_id="Long64_t", event_id="Int_t", source_entry="Long64_t",
               x_um="Double_t", y_um="Double_t", z_um="Double_t")
DOUBLES = "baseline_mv noise_mv snr peak_height_mv peak_voltage_mv peak_time_ns cfd50_time_ns cfd50_voltage_mv cfd50_right_ns charge_8mv_mv_ns charge_above_threshold_mv_ns charge_rectangle_mv_ns charge_left_ns charge_right_ns tot_8mv_ns tot_cfd50_ns t0_ns dt_ns trigger_elapsed_s fit_chi2_ndf fit_residual_rms_mv".split()
INTS = "n_baseline_points n_signal_points cfd50_n_crossings n_points feature_status cfd50_status charge_status tot_8mv_status tot_cfd50_status fit_n_points fit_ndf fit_status".split()
BOOLS = "clipped peak_at_window_edge".split()
ARRAYS = {**dict.fromkeys(DOUBLES, "Double_t"), **dict.fromkeys(INTS, "Int_t"),
          **dict.fromkeys(BOOLS, "Bool_t")}
ANALYSIS_FIELDS = "peak_height_mv peak_voltage_mv noise_mv cfd50_time_ns charge_8mv_mv_ns feature_status cfd50_status charge_status clipped peak_at_window_edge fit_chi2_ndf fit_status tot_8mv_ns tot_cfd50_ns".split()


def forbid_results_input(path):
    path = Path(path).resolve()
    if any(p.lower() == "results" for p in path.parts):
        raise ValueError(f"Analysis input must not depend on a results directory: {path}")
    return path


def validate_tree(tree, fields, arrays=()):
    if not tree or not tree.InheritsFrom("TTree"):
        raise ValueError("Missing feature TTree")
    for name, typename in fields.items():
        leaf = tree.GetLeaf(name)
        length = 4 if name in arrays else 1
        if not leaf or leaf.GetTypeName() != typename or leaf.GetLeafCount() or leaf.GetLenStatic() != length:
            raise ValueError(f"Invalid branch type/shape: {name}, expected {typename}[{length}]")


class FeatureReader:
    def __init__(self, path, index_events=True):
        self.path = forbid_results_input(path)
        self.file = ROOT.TFile.Open(str(self.path), "READ")
        try:
            if not self.file or self.file.IsZombie() or self.file.TestBit(ROOT.TFile.kRecovered):
                raise ValueError("Invalid or recovered feature ROOT file")
            def parameter(name, value):
                obj = self.file.Get(name)
                if not obj or not obj.InheritsFrom("TParameter<int>") or obj.GetVal() != value:
                    raise ValueError(f"Missing or unsupported {name}")
            parameter("complete", 1)
            parameter("feature_schema_version", 2)
            def metadata(name):
                obj = self.file.Get(name)
                if not obj or not obj.InheritsFrom("TObjString"):
                    raise ValueError(f"Missing JSON metadata: {name}")
                return json.loads(str(obj.GetString()))
            self.config = metadata("extraction_config")
            self.provenance = metadata("provenance")
            named = self.file.Get("feature_condition")
            if not named or str(named.GetTitle()) != self.config.get("condition_name"):
                raise ValueError("Feature condition metadata mismatch")
            if (self.config.get("schema_version") != 2 or self.config.get("channel_order") != [1, 2, 3, 4]
                    or self.config.get("charge_threshold_mv") != 8 or self.config.get("cfd_fraction") != .5):
                raise ValueError("Unsupported feature units/threshold/CFD/channel schema")
            units = self.config.get("units", {})
            if units.get("voltage") != "mV" or units.get("time") != "ns" or units.get("position") != "um" or units.get("charge") != "mV ns":
                raise ValueError("Unsupported feature units")
            self.uuid = str(self.file.GetUUID().AsString())
            # The source file is identified by metadata only; it need not exist locally.
            self.run = Path(self.provenance["input_root"]).stem
            self.tree = self.file.Get("features")
            validate_tree(self.tree, {**SCALARS, **ARRAYS}, ARRAYS)
            if {b.GetName() for b in self.tree.GetListOfBranches()} != set(SCALARS) | set(ARRAYS):
                raise ValueError("Unexpected branches in feature schema 2")
            sample_tree = self.file.Get("samples")
            validate_tree(sample_tree, dict(sample_id="Long64_t", n_events_input="Int_t", n_events_written="Int_t",
                                            x_um="Double_t", y_um="Double_t", z_um="Double_t"))
            self.samples = {}
            self.index = {}
            for row in sample_tree:
                sid, total, count = int(row.sample_id), int(row.n_events_input), int(row.n_events_written)
                position = np.array([row.x_um, row.y_um, row.z_um], dtype=float)
                if sid < 0 or sid in self.samples or not 0 <= count <= total or total < 1 or not np.isfinite(position).all():
                    raise ValueError("Invalid sample metadata")
                self.samples[sid] = dict(position=position, input_events=total, written_events=count)
                if index_events:
                    self.index[sid] = np.full(total, -1, dtype=np.int64)
            if not self.samples or sum(v["written_events"] for v in self.samples.values()) != self.tree.GetEntries():
                raise ValueError("Sample/event count mismatch")
            if self.provenance.get("written_events") != self.tree.GetEntries():
                raise ValueError("Feature provenance count mismatch")
            if self.provenance.get("all_input_events") and any(v["written_events"] != v["input_events"] for v in self.samples.values()):
                raise ValueError("Incomplete sample marked as complete input")
            if not index_events:
                return
            self.tree.SetBranchStatus("*", False)
            self.buffers = {}
            for name in ("sample_id", "event_id"):
                self._bind(name, SCALARS[name], 1)
            for entry in range(self.tree.GetEntries()):
                if self.tree.GetEntry(entry) <= 0:
                    raise ValueError("Cannot index feature event")
                sid, eid = (int(self.buffers[k][0]) for k in ("sample_id", "event_id"))
                if sid not in self.index or not 0 <= eid < len(self.index[sid]) or self.index[sid][eid] != -1:
                    raise ValueError("Unknown sample, duplicate or invalid event ID")
                self.index[sid][eid] = entry
            for sid, entries in self.index.items():
                if int((entries >= 0).sum()) != self.samples[sid]["written_events"]:
                    raise ValueError("Missing event IDs")
            for name in ("source_entry", "x_um", "y_um", "z_um"):
                self._bind(name, SCALARS[name], 1)
            for name in ANALYSIS_FIELDS:
                self._bind(name, ARRAYS[name], 4)
        except Exception:
            self.close()
            raise

    def _bind(self, name, typename, length):
        code = {"Long64_t": "q", "Int_t": "i", "Double_t": "d", "Bool_t": "b"}[typename]
        buf = np.zeros(length, dtype=np.bool_) if typename == "Bool_t" else array(code, [0] * length)
        self.buffers[name] = buf
        self.tree.SetBranchStatus(name, True)
        if self.tree.SetBranchAddress(name, buf) < 0:
            raise ValueError(f"Cannot bind branch: {name}")

    def batches(self, sample_ids=None, event_ids=None):
        selected = sorted(self.samples) if sample_ids is None else sample_ids
        if len(selected) != len(set(selected)) or event_ids is not None and len(event_ids) != len(set(event_ids)):
            raise ValueError("Duplicate requested sample/event ID")
        for sid in selected:
            if sid not in self.samples:
                raise ValueError(f"Unknown sample ID: {sid}")
            entries = self.index[sid]
            ids = np.flatnonzero(entries >= 0) if event_ids is None else np.asarray(event_ids, dtype=np.int64)
            if np.any(ids < 0) or np.any(ids >= len(entries)) or np.any(entries[ids] < 0):
                raise ValueError(f"Unavailable event ID in sample {sid}")
            if not len(ids):
                continue
            data = {name: np.empty((len(ids), 4), dtype=bool if name in BOOLS else float if name in DOUBLES else int)
                    for name in ANALYSIS_FIELDS}
            data.update(sample_id=sid, event_ids=ids.copy(), position=self.samples[sid]["position"].copy())
            for i, eid in enumerate(ids):
                if self.tree.GetEntry(int(entries[eid])) <= 0:
                    raise ValueError("Cannot read feature event")
                if self.buffers["sample_id"][0] != sid or self.buffers["event_id"][0] != eid:
                    raise ValueError("Feature identity changed")
                if self.buffers["source_entry"][0] != entries[eid]:
                    raise ValueError("Feature source entry/order mismatch")
                position = [self.buffers[k][0] for k in ("x_um", "y_um", "z_um")]
                if not np.allclose(position, data["position"], atol=1e-6, rtol=0):
                    raise ValueError("Feature/sample coordinate mismatch")
                for name in ANALYSIS_FIELDS:
                    data[name][i] = self.buffers[name]
            yield data

    def close(self):
        if getattr(self, "tree", None):
            self.tree.ResetBranchAddresses()
        if getattr(self, "file", None):
            self.file.Close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()
