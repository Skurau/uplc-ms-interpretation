"""Read an authorized acquisition from registered members or a numeric export."""
import copy
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from canonical import load_json
from intake import RAW_MEMBER, read_trace_csv
from runtime import ROOT, waters_profile
from waters_reader import read_raw


def raw_plan(sheet, preflight, injection):
    source = injection["source_id"]
    plans = []
    for task in sheet["tasks"]:
        method = task.get("method") or task.get("scope", {}).get("method") or {}
        if method.get("raw_functions"):
            plans.append(method["raw_functions"])
    for method in preflight.get("methods", []):
        scope = method.get("scope", {})
        if scope.get("injection_id", injection["injection_id"]) != injection["injection_id"]:
            continue
        doc = method.get("parameters", method.get("method", method))
        if doc.get("raw_functions"):
            plans.append(doc["raw_functions"])
    defaults = sheet.get("raw_functions", [])
    plans.append(injection.get("raw_functions", defaults))
    combined = {}
    for plan in plans:
        for spec in plan:
            fn = spec["function"]
            if fn in combined and combined[fn] != spec:
                raise ValueError(f"conflicting requested extraction for {source} function {fn}")
            combined[fn] = copy.deepcopy(spec)
    if not combined:
        raise ValueError(f"supply frozen raw_functions for acquisition {source}")
    return [combined[k] for k in sorted(combined)]


def read_registered_raw(path, specs, profile):
    expected = waters_profile()
    if not expected or expected != profile:
        raise ValueError("Waters reader profile mismatch")
    # The vendor reader only sees identity-bearing acquisition files.
    with TemporaryDirectory(prefix="uplcms-read-") as temp:
        work = Path(temp)
        raw = work / "acquisition.raw"
        raw.mkdir()
        for member in Path(path).iterdir():
            if member.is_file() and RAW_MEMBER.fullmatch(member.name):
                shutil.copyfile(member, raw / member.name.upper())
        masses = {"+": set(), "-": set()}
        for spec in specs:
            if spec["detector"] == "MS" and spec.get("polarity") in masses:
                into = masses[spec["polarity"]]
                into.update(spec.get("masses", []))
                if spec.get("discover_nominal"):
                    lo, hi = spec["discover_nominal"]
                    if not 1 <= lo <= hi <= 100000:
                        raise ValueError("invalid nominal coverage")
                    into.update(range(lo, hi + 1))
        plan = {"masses": {k: sorted(v) for k, v in masses.items()}, "functions": specs}
        manifest, binary = read_raw(raw, work / "export", candidate_plan=plan, keep_profile=True)
        header = load_json(manifest)
        for component, requirements in expected.items():
            actual = header["reader_dlls"].get(component, {})
            if actual.get("sha256") != requirements["sha256"]:
                raise ValueError("actual DAC component mismatch: " + component)
        native = manifest.parent / "candidate_channels.json"
        header_native = load_json(native)
        kinds = {fn["function"]: fn["type"].lower() for fn in header["functions"]}
        for spec in specs:
            if kinds.get(spec["function"]) == "scan":
                if spec.get("polarity") not in {"+", "-"}:
                    raise ValueError("full-scan native EIC requires confirmed polarity")
        sys.path.insert(0, str(ROOT / "scripts" / "methods" / "v4" / "scripts"))
        from candidate_methods import RAW_SETTINGS, SHAPE_SETTINGS, shape_pick
        from extract_features import dac_traces, pick, profile_scans
        channels = {}
        spectra_needed = {}
        for spec in specs:
            fn = spec["function"]
            full_ms = spec["detector"] == "MS" and kinds.get(fn) == "scan"
            actual = dict(spec)
            if full_ms and "discover_nominal" in actual:
                lo, hi = actual.pop("discover_nominal")
                actual["masses"] = sorted(set(actual.get("masses", [])) | set(range(lo, hi + 1)))
            for meta, index, rt, signal, pda in dac_traces(native if full_ms else manifest,
                                                           None if full_ms else binary, [actual]):
                cid = meta["channel_id"]
                if cid in channels:
                    raise ValueError(f"ambiguous DAC trace {cid}")
                data = {**meta, "function_id": str(fn), "unit": meta.get("intensity_unit"),
                        "actual_wavelength_nm": meta.get("wavelength_nm"), "center_mz": meta.get("mz"),
                        "coordinate_kind": "scan_index"}
                if full_ms:
                    center = meta["mz"]
                    data["extraction_window_mz"] = [center - .5, center + .5]
                if index is None:
                    data.update(coordinates=[], rt_min=[], intensity=[], read_error=meta.get("error"))
                else:
                    data.update(coordinates=list(map(int, index)), rt_min=list(map(float, rt)),
                                intensity=list(map(float, signal)))
                if pda is not None:
                    data["pda_axis_nm"] = pda[0].tolist()
                    data["pda_spectra"] = {str(scan): {"intensity": intensities.tolist()}
                                           for scan, intensities in zip(index, pda[1])}
                if full_ms and index is not None and len(index) >= 3:
                    picker_meta = {**meta, "index_kind": "scan"}
                    wanted = set()
                    for picker, params in ((pick, RAW_SETTINGS), (shape_pick, SHAPE_SETTINGS)):
                        _, peaks = picker(picker_meta, index, rt, signal, None, params, ["registered"])
                        wanted.update(p["apex_scan"] for p in peaks)
                    data["mass_spectra"] = {}
                    for scan in wanted:
                        spectra_needed.setdefault((fn, scan), []).append(data["mass_spectra"])
                if spec.get("intensity_unit") is None:
                    data["unit"] = meta.get("intensity_unit") or ("native DAC MS intensity" if spec["detector"] == "MS" else "native DAC PDA intensity")
                channels[cid] = data
        if spectra_needed and binary:
            functions = {fn for fn, _ in spectra_needed}
            for fn, scan, rt, axis, signal in profile_scans(binary, header, functions):
                stores = spectra_needed.get((fn, scan))
                if stores:
                    spectrum = {"mz": axis.tolist(), "intensity": signal.tolist(),
                                "rt_min": rt, "axis_dtype": "float32", "intensity_dtype": "float32"}
                    for spectra in stores:
                        spectra[str(scan)] = spectrum
        if not channels:
            raise ValueError("no requested DAC channels returned")
        info = {key: header[key] for key in ("functions", "reader_dlls", "instrument")}
        info["limitations"] = header_native["limitations"]
        return channels, info


def read_sources(sheet, state, release, injections=None, cached=None):
    from canonical import digest
    data, errors, inventory = {}, {}, {}
    reused = []
    memo = {} if cached is None else dict(cached)
    for inj in injections if injections is not None else state["injections"]:
        if not inj.get("selected", True):
            continue
        sid, iid = inj["source_id"], inj["injection_id"]
        src = state["sources"][sid]
        specs = raw_plan(sheet, state, inj) if src["kind"] == "raw" else None
        cache_key = digest("read-cache", [release["release_sha256"], src["sha256"], specs])
        try:
            if cache_key in memo:
                reused.append(iid)
            elif specs is None:
                memo[cache_key] = read_trace_csv(src["path"]), {"format": "trace-csv-v1"}
            else:
                memo[cache_key] = read_registered_raw(src["path"], specs, release["waters_reader"])
            data[iid], inventory[iid] = memo[cache_key]
        except (OSError, ValueError, RuntimeError, UnicodeError, KeyError) as exc:
            data[iid] = {}
            # Absolute local bindings are diagnostics only, never scientific identifiers.
            errors[iid] = str(exc).replace(str(src["path"]), sid)
    return data, errors, inventory, memo, reused

