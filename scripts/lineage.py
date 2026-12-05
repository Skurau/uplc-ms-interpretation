"""Version-to-version scientific identity audit, performed after independent computation."""
from collections import defaultdict

from canonical import jcs


def _objects(science):
    traces = {}
    for record in science.get("evidence", []):
        for panel in record.get("panels", []):
            physical = panel.get("trace_definition")
            if not physical or not panel.get("function_id"):
                continue
            key = record["injection_id"], panel["label"]
            signature = jcs([panel["function_id"], physical])
            if key in traces and traces[key] != signature:
                raise ValueError("inconsistent physical trace for " + str(key))
            traces[key] = signature
    peaks, groups = {}, defaultdict(set)
    for trace in science.get("support", {}).get("peak_extraction", []):
        injection, channel = trace["injection_id"], trace["channel_id"]
        signature = traces.get((injection, channel))
        for p in trace.get("peaks", []):
            pid, apex = p["peak_id"], p["apex_coordinate"]
            scope = (injection, channel, trace["family"], apex["kind"])
            position = apex["value"]
            interval = p.get("left_coordinate"), p.get("right_coordinate")
            if pid in peaks and (peaks[pid]["scope"], peaks[pid]["position"]) != (scope, position):
                raise ValueError("inconsistent peak identity: " + pid)
            entry = peaks.setdefault(pid, {"scope": scope, "physical": signature, "position": position, "windows": []})
            if all(type(x) is int for x in interval) and interval[0] <= position <= interval[1]:
                entry["windows"].append(interval)
    for row in [*science.get("support", {}).get("tracking_observations", []),
                *science.get("tables", {}).get("peak_observations", [])]:
        if row.get("group_id") and row.get("peak_id"):
            groups[row["group_id"]].add(row["peak_id"])
    return {"peak_id": peaks, "group_id": dict(groups)}


def _relation(old, new):
    if not old:
        return "added"
    if not new:
        return "removed"
    if old == new:
        return "retained"
    if len(old) == 1 and len(new) > 1:
        return "split"
    if len(new) == 1 and len(old) > 1:
        return "merged"
    return "replaced"


def _unique_edges(edges):
    before, after = defaultdict(set), defaultdict(set)
    for a, b in edges:
        before[a].add(b)
        after[b].add(a)
    return [(a, b) for a, b in sorted(edges) if len(before[a]) == len(after[b]) == 1]


def _reciprocal_peaks(old, new, old_ids, new_ids):
    bins = defaultdict(list)
    for b in new_ids:
        obj = new[b]
        if obj["physical"] is not None and obj["windows"]:
            bins[(obj["scope"], obj["physical"])].append(b)
    edges = set()
    for a in old_ids:
        obj = old[a]
        if obj["physical"] is None or not obj["windows"]:
            continue
        for b in bins[obj["scope"], obj["physical"]]:
            other = new[b]
            if (all(lo <= other["position"] <= hi for lo, hi in obj["windows"]) and
                    all(lo <= obj["position"] <= hi for lo, hi in other["windows"])):
                edges.add((a, b))
    return _unique_edges(edges)


def build_lineage(previous_science, new_science, correction):
    before, after = _objects(previous_science), _objects(new_science)
    records, peak_map = [], defaultdict(set)
    declared = correction.get("lineage", [])
    if not isinstance(declared, list) or any(not isinstance(row, dict) or row.get("object_namespace")
                                             not in before for row in declared):
        raise ValueError("unknown lineage declaration or namespace")
    for ns in ("peak_id", "group_id"):
        old, new = before[ns], after[ns]
        prior, current = set(old), set(new)

        def record(left, right, basis, source=None):
            left, right = sorted(left), sorted(right)
            if not left and not right:
                raise ValueError("empty lineage declaration")
            if not set(left) <= prior or not set(right) <= current:
                raise ValueError("unknown or multiply consumed lineage ID")
            if len(set(left)) != len(left) or len(set(right)) != len(right):
                raise ValueError("repeated ID in lineage declaration")
            prior.difference_update(left)
            current.difference_update(right)
            records.append({"prior_version": correction.get("prior_version"),
                            "analysis_version": correction.get("analysis_version"), "object_namespace": ns,
                            "old_object_ids": left, "new_object_ids": right,
                            "lineage_relation": _relation(left, right),
                            "source_ref": source or correction.get("reference"), "basis": basis})
            if ns == "peak_id":
                for pid in left:
                    peak_map[pid].update(right)

        for row in sorted((r for r in declared if r["object_namespace"] == ns), key=jcs):
            left, right = row.get("old_object_ids"), row.get("new_object_ids")
            if (not isinstance(left, list) or not isinstance(right, list) or
                    not all(isinstance(x, str) and x for x in [*left, *right]) or
                    not row.get("basis") or not (row.get("source_ref") or correction.get("reference"))):
                raise ValueError("lineage requires ID lists, basis and source")
            if not set(left) <= prior or not set(right) <= current:
                raise ValueError("unknown or conflicting explicit lineage ID")
            if (set(left) & set(new)) != (set(right) & set(old)):
                raise ValueError("explicit mapping conflicts with an ID retained in both versions")
            if ns == "peak_id" and left and right:
                objects = [old[x] for x in left] + [new[y] for y in right]
                physical = {x["physical"] for x in objects if x["physical"] is not None}
                if len({x["scope"] for x in objects}) != 1 or len(physical) > 1:
                    raise ValueError("explicit peak lineage crosses acquisition, channel, method or coordinate kind")
            relation = _relation(sorted(left), sorted(right))
            if row.get("lineage_relation", relation) != relation:
                raise ValueError("declared lineage relation conflicts with ID sets")
            record(left, right, row["basis"], row.get("source_ref"))
        for retained in sorted(prior & current):
            record([retained], [retained], "same_content_derived_id")
        if ns == "peak_id":
            edges = _reciprocal_peaks(old, new, prior, current)
            basis = "same_physical_trace_and_coordinate_kind_unique_reciprocal_apex_windows"
        else:
            by_member = defaultdict(set)
            for b in current:
                for member in new[b]:
                    by_member[member].add(b)
            matches = {(a, b) for a in prior for p in old[a] for successor in peak_map.get(p, ())
                       for b in by_member[successor]}
            edges = _unique_edges(matches)
            basis = "unique_groups_sharing_traced_peak_members"
        for a, b in edges:
            record([a], [b], basis)
        for a in sorted(prior):
            record([a], [], "no_unique_successor")
        for b in sorted(current):
            record([], [b], "no_unique_predecessor")
    return {"result_lineage": records}
