"""Describe the unscreened nominal m/z intervals of a representative-ion panel."""
from math import floor


def representative_scope(function, span, selected):
    excluded = []
    if span:
        start, last = (floor(value + .5) for value in span)
        for mass in sorted({m for m in selected if start <= m <= last}):
            if mass > start:
                excluded.append([start, mass - 1])
            start = mass + 1
        if start <= last:
            excluded.append([start, last])
    return {"mode": "confirmed_representative", "function": function, "selected_mz": selected,
            "acquired_mz_bounds": list(span) if span else None, "unsearched_nominal_intervals": excluded}


def scope_heading(scopes, language):
    grouped = {}
    en = language == "en"
    for s in scopes:
        spans = s["unsearched_nominal_intervals"]
        label = ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in spans)
        if not label:
            label = ("none" if en else "无") if s["acquired_mz_bounds"] else ("unknown bounds" if en else "采集边界未知")
        grouped.setdefault(label, []).append(f"{s['injection_id']}/F{s['function']}")
    if not grouped:
        return ""
    prefix = "Representative-ion screen. Unsearched nominal m/z" if en else "代表离子筛查，未搜索的名义 m/z 区间"
    return prefix + " · " + " | ".join(f"{', '.join(labels)} ({intervals})" for intervals, labels in grouped.items())
