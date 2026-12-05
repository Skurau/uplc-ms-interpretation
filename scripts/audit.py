"""Bit-preserving scientific projections, physical delivery integrity and stage comparison."""
import hashlib
import math
import struct
from pathlib import Path

from canonical import digest, load_json
from runtime import sha

STAGES = ("input", "decision", "arrays", "science", "layout")
PRESENTATION = {"evidence_page", "evidence_pages", "pdf_page", "plot_slot", "display_order",
                "injection_label", "sample_label", "display_name", "language", "layout", "zh", "en"}


def numbers(value):
    if type(value) is float:
        return {"dtype": "float64", "bits": struct.pack(">d", value).hex()}
    if isinstance(value, dict):
        return {k: numbers(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [numbers(v) for v in value]
    return value


def vector(values, dtype):
    stream, mask = hashlib.sha256(), hashlib.sha256()
    fmt = {"float64": ">d", "float32": ">f", "int64": ">q"}[dtype]
    for value in values:
        missing = value is None
        mark = 0 if missing else 1
        if not missing and dtype != "int64" and not math.isfinite(value):
            mark = 2 if math.isnan(value) else 3 if value > 0 else 4
        stream.update(struct.pack(fmt, 0 if missing else value))
        mask.update(bytes([mark]))
    return {"dtype": dtype, "shape": [len(values)], "sha256": stream.hexdigest(), "mask": mask.hexdigest()}


def array_projection(curves, state, inventory):
    result = []
    for row in state["injections"]:
        iid = row["injection_id"]
        if iid not in curves:
            continue
        identity = row["stable_injection_id"]
        if not curves[iid]:
            result.append({"injection_id": identity, "status": state["read_errors"].get(iid, "no_channels")})
        for cid, trace in sorted(curves[iid].items()):
            scientific = {k: v for k, v in trace.items()
                          if k not in ("coordinates", "rt_min", "intensity", "pda_axis_nm", "pda_spectra", "mass_spectra")}
            scientific.update(injection_id=identity, channel_id=cid)
            for role in ("coordinates", "rt_min", "intensity"):
                scientific[role] = vector(trace[role], "int64" if role == "coordinates" else
                                          trace.get(role + "_dtype", "float64"))
            if "pda_axis_nm" in trace:
                scientific["pda_axis_nm"] = vector(trace["pda_axis_nm"], "float32")
                scientific["pda_spectra"] = {idx:vector(row["intensity"], "float32")
                                             for idx, row in trace["pda_spectra"].items()}
            if "mass_spectra" in trace:
                scientific["mass_spectra"] = {idx:{"mz":vector(row["mz"], "float32"),
                                                    "intensity":vector(row["intensity"], "float32"),
                                                    "rt_min":row["rt_min"]} for idx, row in trace["mass_spectra"].items()}
            result.append(numbers(scientific))
    return {"channels": sorted(result, key=lambda r: (r["injection_id"], r.get("channel_id", ""))),
            "acquisition": numbers(inventory)}


def science_projection(science):
    def clean(value):
        if isinstance(value, dict):
            return {k: clean(v) for k, v in value.items() if k not in PRESENTATION}
        if isinstance(value, list):
            return [clean(x) for x in value]
        return value
    # Evidence identifiers and scientific associations are signed separately from panel geometry.
    evidence = [{k: v for k, v in e.items() if k in {"evidence_id", "task_id", "injection_id",
                 "group_id", "target_id", "peak_ids", "hypothesis_ids", "subjects", "subject_ids", "status",
                 "reason", "details"}} for e in science["evidence"]]
    payload = {k: v for k, v in science.items() if k not in {"evidence", "exploratory", "layout"}}
    return numbers(clean({**payload, "evidence": evidence}))


def deliverable_hashes(directory):
    return {p.relative_to(directory).as_posix(): sha(p) for p in sorted(directory.rglob("*"))
            if p.is_file() and p != directory / "reproduce/results/receipt.json"}


def verify_seal(directory):
    directory = Path(directory)
    results = directory / "reproduce/results"
    receipt = load_json(results / "receipt.json")
    if receipt.get("qualification") != "qualification_pending":
        raise ValueError("expected a sealed local candidate")
    actual = deliverable_hashes(directory)
    expected = receipt["file_sha256"]
    for name in sorted(expected.keys() | actual.keys()):
        if expected.get(name) != actual.get(name):
            raise ValueError(f"sealed file mismatch: {name}")
    for stage in STAGES:
        projection = load_json(results / (stage + "-projection.json"))
        if digest(stage, projection) != receipt[stage + "_sha256"]:
            raise ValueError(f"sealed projection mismatch: {stage}")
    pair = {k: receipt[k] for k in ("science_sha256", "layout_sha256")}
    if digest("result", pair) != receipt["result_sha256"]:
        raise ValueError("composite result mismatch")
    return receipt


def difference(a, b, path="$"):
    if type(a) is not type(b):
        return path
    if isinstance(a, dict):
        for k in sorted(a.keys() | b.keys()):
            if k not in a or k not in b:
                return f"{path}.{k}"
            mismatch = difference(a[k], b[k], f"{path}.{k}")
            if mismatch:
                return mismatch
    elif isinstance(a, list):
        for i, (left, right) in enumerate(zip(a, b)):
            mismatch = difference(left, right, f"{path}[{i}]")
            if mismatch:
                return mismatch
        if len(a) != len(b):
            return f"{path}.length"
    elif a != b:
        return path
    return None


def compare(left, right):
    ra, rb = verify_seal(left), verify_seal(right)
    stages = ("input", "release", "decision", "arrays", "science", "layout", "result")
    for stage in stages:
        key = stage + "_sha256"
        if ra[key] == rb[key]:
            continue
        field = stage
        if stage in STAGES:
            name = Path("reproduce/results") / (stage + "-projection.json")
            field = difference(load_json(left / name), load_json(right / name))
            if stage == "arrays":
                name = Path("reproduce/results/traces.json")
                field = difference(load_json(left / name), load_json(right / name)) or field
        return {"qualification": "different", "first_stage": stage, "field": field,
                "left_sha256": ra[key], "right_sha256": rb[key]}
    return {"comparison": "all_stages_match", "qualification": "qualification_pending",
            "left_machine": ra["machine"], "right_machine": rb["machine"],
            "result_sha256": ra["result_sha256"],
            "reason": "Evaluator must check independent machines, qualification scope and sealed expectations."}

