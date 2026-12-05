"""Keep Waters SIR masses and MRM transitions attached to their acquired chromatograms."""

import math


def same_mass(left, right):
    # DAC exposes float32 method coordinates; allow only its rounding to the stored setpoint.
    return all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v > 0
               for v in (left, right)) and math.isclose(left, right, rel_tol=6e-8, abs_tol=1e-6)


def matches_transition(record, target):
    return (str(record.get("acquisition_type", "")).upper() == "MRM"
            and target.get("polarity") in ("+", "-") and target["polarity"] == record.get("polarity")
            and all(same_mass(record.get(key), target.get(key)) for key in ("precursor_mz", "product_mz")))


def targeted_spec(function):
    return {"function": function["function"], "detector": "MS", "polarity": function.get("polarity") or "unknown",
            "channel_indices": list(range(1, function["chromatogram_channels"] + 1)),
            "intensity_unit": function.get("intensity_unit") or "native DAC MS intensity"}


def targeted_traces(function, curves, spec):
    fn, kind = function["function"], function["type"].upper()
    polarity = function.get("polarity", "unknown")
    given = spec.get("polarity", "unknown")
    if spec.get("detector") != "MS" or "discover_nominal" in spec or given not in ("+", "-", "unknown"):
        raise ValueError(f"Unsupported directed-channel request at F{fn}")
    if polarity in ("+", "-") and given in ("+", "-") and given != polarity:
        raise ValueError(f"Polarity mismatch at F{fn}")
    if polarity not in ("+", "-"):
        polarity = given
    choices = [key for key in ("channel_indices", "masses", "transitions") if key in spec]
    if (len(choices) != 1 or choices[0] == "masses" and kind != "SIR"
            or choices[0] == "transitions" and kind != "MRM"):
        raise ValueError(f"Select {kind} channels by index, SIR mass, or complete MRM transition at F{fn}")
    choice = choices[0]
    requested = spec[choice]
    if not isinstance(requested, list) or not requested:
        raise ValueError(f"Empty selected channel list at F{fn}")
    channels = {c["channel_index"]: c for c in curves if c.get("function") == fn and "channel_index" in c}
    if (len([c for c in curves if c.get("function") == fn and "channel_index" in c]) != len(channels)
            or set(channels) != set(range(1, function["chromatogram_channels"] + 1))):
        raise ValueError(f"Missing or duplicate acquired channel indices at F{fn}")
    chosen = set()
    for request in requested:
        if choice == "channel_indices":
            matches = [request] if type(request) is int and request in channels else []
        elif choice == "masses":
            matches = [i for i, c in channels.items() if same_mass(c.get("channel"), request)]
        else:
            matches = [i for i, c in channels.items() if isinstance(request, dict) and
                       all(same_mass(c.get(k), request.get(k)) for k in ("precursor_mz", "product_mz"))]
        if len(matches) != 1 or matches[0] in chosen:
            raise ValueError(f"Expected a unique acquired {kind} channel for {request} at F{fn}")
        chosen.add(matches[0])
    for index in sorted(chosen):
        curve = channels[index]
        coords = ({"mz": curve.get("channel")} if kind == "SIR" else
                  {key: curve.get(key) for key in ("precursor_mz", "product_mz")})
        if not all(same_mass(v, v) for v in coords.values()):
            raise ValueError(f"Invalid {kind} mass coordinates at F{fn}/Ch{index}")
        identity = ">".join(str(v) for v in coords.values())
        meta = {"detector": "MS", "channel_id": f"F{fn}:{kind}:Ch{index}:{identity}:{polarity}",
                "timebase": f"F{fn}:MS", "source_type": "targeted_chromatogram", "acquisition_type": kind,
                "channel_index": index, "polarity": polarity, "index_kind": "scan",
                "intensity_unit": spec.get("intensity_unit") or "native DAC MS intensity", **coords}
        if kind == "MRM":
            meta["mz"] = meta["precursor_mz"]
        yield meta, curve["scans"], curve["times"], curve["signal"], None
