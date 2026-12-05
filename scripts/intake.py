"""Read only explicitly declared inputs. Preflight returns diagnostics, never writes."""
import copy
import csv
import math
import re
from datetime import datetime
from decimal import Decimal, localcontext
from pathlib import Path, PureWindowsPath

from canonical import controlled, digest, file_sha256, jcs, load_json, normalize, stable_id


TASKS = ("known_target", "candidate_comparison", "feature_tracking", "structure_hypothesis")
KINDS = {"raw", "trace_export", "sample_conditions", "reference_standard", "calibration",
         "history", "candidate_list", "literature_snapshot", "method_attachment",
         "user_confirmation", "other_authorized"}
ROLES = {"target", "standard", "analytical_blank", "reaction_control", "wash", "other"}
RAW_MEMBER = re.compile(r"_(?:FUNC[0-9]{3}\.(?:DAT|IDX|STS)|CHRO[0-9]{3}\.DAT|"
                        r"FUNCTNS\.INF|HEADER\.TXT|CHROMS\.INF|INLET\.INF|EXTERN\.INF)", re.I | re.ASCII)
SHA = re.compile(r"[0-9a-f]{64}")


def waters_manifest(path):
    path = Path(path)
    if path.suffix.lower() != ".raw" or not path.is_dir():
        raise ValueError("expected a Waters .raw directory")
    registered, audit, seen = [], [], set()
    for item in sorted(path.rglob("*"), key=lambda p: p.relative_to(path).as_posix().encode("utf-8")):
        if item.is_symlink() or not item.resolve().is_relative_to(path.resolve()):
            raise ValueError(f"RAW member links outside the acquisition or is a symlink: {item.name}")
        if not item.is_file():
            continue
        name = item.relative_to(path).as_posix()
        record = {"name": name, "bytes": item.stat().st_size, "sha256": file_sha256(item)}
        audit.append(record)
        if RAW_MEMBER.fullmatch(name):
            name = name.upper()
            if name in seen:
                raise ValueError(f"ambiguous RAW member: {name}")
            seen.add(name)
            registered.append({**record, "name": name})
    if not registered:
        raise ValueError("no registered Waters acquisition members")
    registered.sort(key=lambda item: item["name"].encode("utf-8"))
    return {"sha256": digest("raw-members", registered), "registered": registered, "audit": audit}


def source_path(roots, row):
    root_id, name = row.get("root_id"), row.get("relative_path")
    if not isinstance(root_id, str) or root_id not in roots:
        raise ValueError("supply the declared logical root binding")
    if not isinstance(name, str) or not name or PureWindowsPath(name).anchor or ".." in PureWindowsPath(name).parts:
        raise ValueError("a relative path within the bound root is required")
    base = Path(roots[root_id]).resolve(strict=True)
    path = base.joinpath(*PureWindowsPath(name).parts).resolve(strict=True)
    if path == base or not path.is_relative_to(base):
        raise ValueError("source outside the bound root")
    return path


def _reading(value, row, name):
    value = value.strip()
    if value.lower() in ("", "na", "null"):
        return None
    try:
        return float(value)
    except ValueError as exc:
        raise ValueError(f"row {row}: invalid numeric {name}") from exc


def read_trace_csv(path):
    """Versioned long-table CSV. Source order and missing records are preserved."""
    allowed = {"rt_min", "intensity", "channel_id", "function_id", "detector", "polarity",
               "unit", "scan_index", "observed_mz", "wavelength_nm", "center_mz"}
    channels = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames or []
        if not {"rt_min", "intensity"}.issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError("trace CSV requires unique headers rt_min and intensity")
        if set(fields) - allowed:
            raise ValueError("unmapped trace CSV columns: " + ", ".join(sorted(set(fields) - allowed)))
        kind = "scan_index" if "scan_index" in fields else "point_index"
        seen_scans = {}
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"row {reader.line_num}: CSV column count differs from header")
            channel = controlled(row.get("channel_id", "single"))
            if not channel:
                raise ValueError(f"row {reader.line_num}: missing channel_id")
            meta = {"channel_id": channel, "function_id": controlled(row.get("function_id", "single")),
                    "detector": row.get("detector") or None, "polarity": row.get("polarity") or None,
                    "unit": row.get("unit") or None}
            for key in ("center_mz", "observed_mz", "wavelength_nm"):
                if key in row:
                    meta[key] = _reading(row[key], reader.line_num, key)
                    if meta[key] is not None and not math.isfinite(meta[key]):
                        raise ValueError(f"row {reader.line_num}: nonfinite {key}")
            if "wavelength_nm" in meta:
                meta["actual_wavelength_nm"] = meta["wavelength_nm"]
            if channel not in channels:
                channels[channel] = {**meta, "rt_min": [], "intensity": [], "coordinates": [],
                                     "coordinate_kind": kind, "source_rows": [], "missing_records": []}
                seen_scans[channel] = set()
            trace = channels[channel]
            if any(trace[k] != v for k, v in meta.items()):
                raise ValueError(f"row {reader.line_num}: channel metadata changed in {channel}")
            if kind == "scan_index":
                if not re.fullmatch(r"[0-9]+", row["scan_index"]):
                    raise ValueError(f"row {reader.line_num}: missing or invalid instrument scan index")
                index = int(row["scan_index"])
                if index in seen_scans[channel]:
                    raise ValueError(f"row {reader.line_num}: duplicate scan index in {channel}")
                seen_scans[channel].add(index)
            else:
                index = len(trace["coordinates"]) + 1
            trace["coordinates"].append(index)
            trace["source_rows"].append(reader.line_num)
            for column in ("rt_min", "intensity"):
                value = _reading(row[column], reader.line_num, column)
                if value is None or not math.isfinite(value):
                    state = ("missing" if value is None else "nan" if math.isnan(value) else
                             "positive_infinity" if value > 0 else "negative_infinity")
                    trace["missing_records"].append({"field": column, "coordinate": index,
                                                     "source_row": reader.line_num, "class": state})
                    value = None
                trace[column].append(value)
    if not channels:
        raise ValueError("trace CSV contains no data records")
    return channels


def _well_key(row):
    match = re.fullmatch(r"([A-Za-z]+)0*([1-9][0-9]*)", str(row.get("well_id") or ""))
    position = 0
    if match:
        for char in match.group(1).upper():
            position = position * 26 + ord(char) - 64
    when = row.get("acquisition_time")
    try:
        dt = datetime.fromisoformat(when.replace("Z", "+00:00"))
        instant = dt.timestamp() if dt.utcoffset() is not None else None
    except (AttributeError, TypeError, ValueError, OSError, OverflowError):
        instant = None
    plate = str(row.get("plate_id") or "")
    return (not plate, plate.encode("utf8"), not match, position, int(match.group(2)) if match else 0,
            instant is None, instant or 0, row["stable_injection_id"])


def _identifier(value):
    return isinstance(value, str) and bool(value.strip())


def _factors(conditions):
    # Only unambiguous, multiplicative laboratory units have a common basis.
    scales = {"µL": ("L", -6), "μL": ("L", -6), "uL": ("L", -6), "mL": ("L", -3),
              "L": ("L", 0), "mg": ("g", -3), "g": ("g", 0), "mmol": ("mol", -3),
              "µmol": ("mol", -6), "μmol": ("mol", -6), "umol": ("mol", -6), "mol": ("mol", 0),
              "mM": ("mol/L", -3), "M": ("mol/L", 0), "mol/L": ("mol/L", 0)}
    out = {}
    for name, item in conditions.items():
        if not isinstance(item, dict) or not {"value", "unit"} <= item.keys():
            out[name] = item
            continue
        if not _identifier(item["unit"]):
            raise ValueError(f"missing unit for {name}")
        v = item["value"]
        if item["unit"] not in scales:
            out[name] = item
            continue
        if type(v) not in (int, float, str) or not re.fullmatch(
                r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", str(v)):
            raise ValueError(f"invalid quantity for {name}")
        unit, shift = scales[item["unit"]]
        with localcontext() as ctx:
            ctx.prec = max(34, len(str(v)) + 2)
            val = Decimal(str(v))
            if abs(val.adjusted()) > 308:
                raise ValueError(f"quantity out of range for {name}")
            val = val.scaleb(shift)
            out[name] = {**item, "unit": unit, "value": format(val.normalize(), "f") if val else "0"}
    return out


def _scoped(scope, batch, tasks, injections):
    if not isinstance(scope, dict) or not scope:
        return False
    return all(_identifier(key) and value is not None and value != "" for key, value in scope.items()) and (
        ("batch_id" not in scope or batch == scope["batch_id"]) and
        ("task_id" not in scope or _identifier(scope["task_id"]) and scope["task_id"] in tasks) and
        ("injection_id" not in scope or _identifier(scope["injection_id"]) and scope["injection_id"] in injections))


def _reference(ref, sources, release_id):
    if isinstance(ref, dict):
        return _identifier(ref.get("source_id")) and ref["source_id"] in sources and bool(ref.get("locator", ref["source_id"]))
    if not _identifier(ref):
        return False
    origin = ref.split("#", 1)[0]
    return origin in sources or origin in {"task_sheet", "original_request", release_id}


def _question(rule, scope, options, subjects=(), prompt=None):
    question_id = stable_id("question_id", {"question_type": rule, "canonical_scope": scope,
                            "sorted_subject_ids": sorted(subjects), "question_definition_version": "1"})
    choices = []
    for option in options:
        oid = stable_id("option_id", {"question_id": question_id, "option_type": rule,
                                      "bound_value_with_unit_and_source": option})
        choices.append({**option, "option_id": oid})
    if len(set(x["option_id"] for x in choices)) != len(choices):
        raise ValueError(f"duplicate options for {rule}")
    choices.sort(key=lambda item: item["option_id"])
    return {"question_id": question_id, "rule_id": rule, "scope": scope, "options": choices,
            "prompt": prompt or rule}


class _Answers:
    def __init__(self, rows, issue, sources, release):
        self.provided, self.generated, self.values = {}, {}, {}
        self.issue, self.sources, self.release = issue, sources, release
        for row in rows:
            qid = row.get("question_id")
            if not _identifier(qid) or qid in self.provided:
                issue("answer.duplicate_or_missing_id", str(qid))
            else:
                self.provided[qid] = row

    def ask(self, rule, scope, options, *, subjects=(), custom=None, prompt=None, round_no=1):
        q = _question(rule, scope, options, subjects, prompt)
        q["round"] = round_no
        qid = q["question_id"]
        if qid in self.generated:
            self.issue("question.duplicate", qid)
            return None
        self.generated[qid] = q
        row = self.provided.get(qid)
        if not row:
            return None
        answer = row.get("answer") or {}
        if not isinstance(answer, dict) or row.get("scope") != scope:
            self.issue("answer.scope_or_shape", qid)
            return None
        if not answer.get("mode"):
            return None
        if row.get("confirmation_ref") and not _reference(row["confirmation_ref"], self.sources, self.release):
            self.issue("answer.confirmation_ref", qid)
            return None
        if answer["mode"] == "option":
            bound = next((v for v in q["options"] if v["option_id"] == answer.get("option_id")), None)
            if not bound or any(k in answer and answer[k] is not None and jcs(answer[k]) != jcs(bound[k])
                                for k in ("value", "unit", "reference")):
                self.issue("answer.option_binding", qid)
                return None
        elif answer["mode"] == "custom":
            if (custom is None or answer.get("option_id") is not None or
                    not _reference(answer.get("reference"), self.sources, self.release) or not custom(answer)):
                self.issue("answer.custom_value", qid)
                return None
            bound = {k: answer.get(k) for k in ("value", "unit", "reference")}
        else:
            self.issue("answer.mode", qid)
            return None
        item = {"question_id": qid, "scope": scope, "mode": answer["mode"], **bound}
        if row.get("confirmation_ref"):
            item["confirmation_ref"] = row["confirmation_ref"]
        self.values[qid] = item
        return bound["value"]

    def finish(self):
        for qid in sorted(self.provided.keys() - self.generated.keys()):
            self.issue("answer.unconsumed", qid)
        for qid in sorted(self.generated.keys() - self.values.keys()):
            self.issue("answer.required", qid)


def _boundaries_valid(row):
    span = row.get("boundaries")
    if not isinstance(span, dict):
        return False
    left, right = span.get("left"), span.get("right")
    unit = span.get("unit")
    if isinstance(left, dict) and isinstance(right, dict):
        if left.get("kind") != right.get("kind") or left.get("kind") not in {"point_index", "scan_index"}:
            return False
        unit, left, right = left["kind"], left.get("value"), right.get("value")
    if unit in {"point_index", "scan_index"}:
        minimum = 1 if unit == "point_index" else 0
        return type(left) is int and type(right) is int and minimum <= left < right
    return unit in {"s", "min"} and all(type(v) in (int, float) and math.isfinite(v)
                                       for v in (left, right)) and 0 <= left < right


def _scientific_ref(row, sources, sheet_path, roots):
    if row["kind"] not in KINDS:
        raise ValueError("unrecognized source kind")
    path = source_path(roots, row)
    if sheet_path and path == Path(sheet_path).resolve():
        raise ValueError("the task sheet cannot reference itself")
    manifest = waters_manifest(path) if row["kind"] == "raw" else None
    actual = manifest["sha256"] if manifest is not None else file_sha256(path)
    supplied = row.get("sha256")
    if not isinstance(supplied, str) or not SHA.fullmatch(supplied) or actual != supplied:
        raise ValueError(f"source SHA-256 mismatch or missing; observed {actual}")
    anchor = row.get("portable_acquisition_anchor", row["source_id"])
    if not _identifier(anchor):
        raise ValueError("portable acquisition anchor required")
    sid = stable_id("source_id", {"source_kind": row["kind"], "portable_acquisition_anchor": anchor,
                                  "source_content_sha256": actual})
    if any(s["persistent_id"] == sid for s in sources.values()):
        raise ValueError("duplicate logical source identity")
    result = {**row, "path": str(path), "sha256": actual, "persistent_id": sid}
    if manifest is not None:
        result.update({"registered_members": manifest["registered"], "local_members": manifest["audit"]})
    return result


def _methods(refs, tasks, attachments, sources, release, batch, injections, issue):
    methods, effective = [], {}
    catalog = release.get("methods", [])
    if isinstance(catalog, dict):
        catalog = list(catalog.values())
    for ref in refs:
        scope = ref.get("scope", {})
        if not _scoped(scope, batch, tasks, injections):
            issue("method.scope", str(scope))
            continue
        mid, version, source = ref.get("method_id"), ref.get("method_version"), ref.get("attachment_source_id")
        if not all(_identifier(v) for v in (mid, version)):
            issue("method.identity", str(scope))
            continue
        if source:
            method = attachments.get(source)
            if sources.get(source, {}).get("kind") != "method_attachment" or not isinstance(method, dict):
                issue("method.attachment", str(source))
                continue
            fingerprint = sources[source]["sha256"]
        else:
            matches = [m for m in catalog if isinstance(m, dict) and m.get("method_id") == mid
                       and m.get("method_version") == version]
            if len(matches) != 1:
                issue("method.registry", f"{mid} {version}")
                continue
            method = matches[0]
            fingerprint = digest("method", method)
        if method.get("method_id") != mid or method.get("method_version") != version:
            issue("method.version", mid)
            continue
        params = method.get("parameters", method.get("method", method))
        if not isinstance(params, dict):
            issue("method.parameters", mid)
            continue
        tasks_in_scope = [scope["task_id"]] if "task_id" in scope else list(tasks)
        if set(scope) - {"batch_id", "task_id"}:
            issue("method.unsupported_scope", str(scope))
            continue
        for tid in tasks_in_scope:
            if tid in effective:
                issue("method.ambiguous", tid)
            else:
                effective[tid] = copy.deepcopy(params)
        methods.append({**ref, "sha256": fingerprint, "parameters": params})
    return sorted(methods, key=jcs), effective


def _combine_method(base, additions, path="method"):
    merged = copy.deepcopy(base)
    for key, value in additions.items():
        if key not in merged:
            merged[key] = copy.deepcopy(value)
        elif isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = _combine_method(merged[key], value, path + "." + key)
        elif jcs(merged[key]) != jcs(value):
            raise ValueError(path + "." + key)
    return merged


def _representatives(sheet, tasks, injections, answers, sources, release_id, issue):
    reps, batch = [], sheet.get("batch_id")
    by_id = {row["injection_id"]: row for row in injections}
    for row in sheet["representative_injections"]:
        scope, selected = row.get("scope"), row.get("injection_ids")
        if (not _scoped(scope, batch, tasks, by_id) or not isinstance(selected, list) or not selected or
                any(not _identifier(i) or i not in by_id or not by_id[i]["selected"] for i in selected)
                or len(selected) != len(set(selected)) or not _reference(row.get("reference"), sources, release_id)):
            issue("representative.invalid", str(scope))
            continue
        reps.append({**row, "origin": "supplied"})
    for task in tasks.values():
        method = task.get("method", {})
        rule = method.get("representative_rule")
        if not rule and not method.get("requires_representative"):
            continue
        tid = task["task_id"]
        scope = {"batch_id": batch, "task_id": tid}
        if any(r["scope"].get("task_id", tid) == tid and set(r["scope"]) <= {"batch_id", "task_id"} for r in reps):
            continue
        eligible = [r for r in injections if r["selected"] and r["role"] == "target"
                    and (not task.get("scope", {}).get("injection_ids")
                         or r["injection_id"] in task["scope"]["injection_ids"])]
        if not eligible:
            issue("representative.no_eligible", tid)
            continue
        if rule:
            if (not isinstance(rule, dict) or rule.get("id") != "stratified-stable-v1" or
                    type(rule.get("count_per_stratum")) is not int or rule["count_per_stratum"] < 1 or
                    not isinstance(rule.get("stratify_by", []), list)):
                issue("representative.rule", tid)
                continue
            strata = {}
            for row in sorted(eligible, key=lambda r: r["stable_injection_id"]):
                keys = rule.get("stratify_by", [])
                values = [row.get(k, row.get("conditions", {}).get(k)) for k in keys if _identifier(k)]
                if len(values) != len(keys) or any(v is None for v in values):
                    issue("representative.stratum", row["injection_id"])
                    continue
                strata.setdefault(jcs(values), []).append(row["injection_id"])
            selected = [v for key in sorted(strata) for v in strata[key][:rule["count_per_stratum"]]]
            origin = "release_or_attached_method"
        else:
            opts = [{"value": [r["injection_id"]], "unit": None, "reference": r["source_id"]} for r in eligible]
            ids = {r["injection_id"] for r in eligible}
            def valid(answer):
                xs = answer.get("value")
                return (isinstance(xs, list) and bool(xs) and all(_identifier(x) and x in ids for x in xs)
                        and len(set(xs)) == len(xs) and answer.get("unit") is None)
            selected = answers.ask("select_representative", scope, opts, subjects=ids, custom=valid,
                                   prompt="请选择需要试算并复核的代表进样。", round_no=2)
            origin = "answer"
        if selected:
            reps.append({"scope": scope, "injection_ids": selected, "origin": origin})
    return sorted(reps, key=jcs)


def _method_questions(task, answers, batch, issue):
    """A frozen method can declare target/channel-specific choices and dependencies."""
    method = task.get("method", {})
    definitions = method.get("questions", [])
    if not isinstance(definitions, list):
        issue("method.questions", task["task_id"])
        return
    pending, applied = [], {}
    for item in definitions:
        if not isinstance(item, dict) or not _identifier(item.get("field")):
            issue("method.question_definition", task["task_id"])
            continue
        extra = item.get("scope", {})
        if not isinstance(extra, dict) or "batch_id" in extra or "task_id" in extra:
            issue("method.question_scope", item["field"])
            continue
        field = item["field"]
        scope = {"batch_id": batch, "task_id": task["task_id"], **extra}
        pending.append((field, scope, item))
    done = set()
    pending.sort(key=lambda x: (jcs(x[1]), x[0]))
    for round_no in range(1, len(pending) + 2):
        remaining = []
        previous = set(done)
        for field, scope, item in pending:
            key = (jcs(scope), field)
            needs = item.get("when")
            if needs:
                if not isinstance(needs, dict) or not _identifier(needs.get("field")) or "equals" not in needs:
                    issue("method.question_dependency", field)
                    continue
                parent = (key[0], needs["field"])
                if parent not in previous:
                    remaining.append((field, scope, item))
                    continue
                if parent not in applied or jcs(applied[parent]) != jcs(needs["equals"]):
                    done.add(key)
                    continue
            options = item.get("options", [])
            if (not isinstance(options, list) or any(not isinstance(o, dict) or "value" not in o or
                    not _reference(o.get("reference"), answers.sources, answers.release) for o in options)):
                issue("method.question_options", field)
                continue
            contract = item.get("custom")
            def valid(answer):
                if not isinstance(contract, dict) or answer.get("unit") != contract.get("unit"):
                    return False
                value = answer.get("value")
                kind = contract.get("type")
                if kind == "number" or kind == "integer":
                    return (type(value) in ((int,) if kind == "integer" else (int, float)) and math.isfinite(value)
                            and contract.get("min", -math.inf) <= value <= contract.get("max", math.inf))
                return kind == "string" and _identifier(value) and ("allowed" not in contract or value in contract["allowed"])
            opts = [{k: o.get(k) for k in ("value", "unit", "reference")} for o in options]
            value = answers.ask("method." + field, scope, opts, custom=valid if contract else None,
                                prompt=item.get("prompt"), round_no=round_no + 1)
            if value is not None:
                applied[key] = value
                if not item.get("scope"):
                    method[field] = value
                else:
                    method.setdefault("scoped_values", []).append({"scope": scope, "field": field, "value": value})
            done.add(key)
        if len(remaining) == len(pending):
            if remaining:
                issue("method.dependency_cycle_or_missing", task["task_id"])
            break
        pending = remaining
    if "scoped_values" in method:
        method["scoped_values"].sort(key=jcs)


def _select(rows, answers, batch, issue):
    groups = {}
    for row in rows:
        group = row.get("repeat_group") or row.get("technical_repeat_group")
        key = ("technical", group) if group else ("sample", row["sample_id"])
        groups.setdefault(key, []).append(row)
    for (kind, anchor), group in sorted(groups.items()):
        if len(group) == 1:
            group[0]["selected"] = group[0].get("selected", True)
            continue
        if all(row.get("independent_reaction_id") for row in group) and len(
                {row["independent_reaction_id"] for row in group}) == len(group):
            for row in group:
                row["selected"] = row.get("selected", True)
            continue
        explicit = [row for row in group if row.get("selected") is True]
        if all(type(row.get("selected")) is bool for row in group):
            if not explicit:
                issue("injection.all_excluded", str(anchor))
            elif any(not row.get("selection_ref", row.get("mapping_ref")) for row in group):
                issue("injection.selection_basis", str(anchor))
            continue
        if explicit:
            issue("injection.incomplete_selection", str(anchor))
            continue
        options = [{"value": r["injection_id"], "unit": None, "reference": r["source_id"]}
                   for r in group if r.get("selected") is not False]
        ids = sorted(r["injection_id"] for r in group)
        selected = answers.ask("select_final_injection", {"batch_id": batch, "repeat_scope": kind,
                               "repeat_anchor": anchor}, options, subjects=ids, prompt="请按实验记录选择最终进样。")
        for row in group:
            row["selected"] = row["injection_id"] == selected


def _science_questions(sheet, tasks, attachments, validator, answers, issue):
    def validated():
        try:
            return validator({**sheet, "tasks": list(tasks.values())}, attachments)
        except (ValueError, TypeError, KeyError, IndexError, AttributeError) as exc:
            issue("method.invalid_shape", str(exc))
            return []

    def number(x):
        return type(x) in (int, float) and math.isfinite(x)

    def win(x):
        return isinstance(x, list) and len(x) == 2 and all(map(number, x)) and 0 <= x[0] < x[1]

    def rows(x):
        return isinstance(x, list) and bool(x) and all(isinstance(r, dict) for r in x)

    def names(x):
        return isinstance(x, list) and bool(x) and all(_identifier(v) for v in x) and len(x) == len(set(x))

    contracts = {"targets": (None, rows), "mass_groups": (None, rows), "channels": (None, names),
                 "rt_window_min": ("min", win), "is_rt_window_min": ("min", win),
                 "rt_tolerance_min": ("min", lambda x: number(x) and x >= 0),
                 "mz_tolerance": ("m/z", lambda x: number(x) and x >= 0),
                 "uv_similarity": ("1", lambda x: number(x) and 0 <= x <= 1),
                 "sample_blank_fold": ("1", lambda x: number(x) and x > 0),
                 "fold_limits": ("1", lambda x: win(x) and 0 < x[0] < 1 < x[1]),
                 "requested_wavelength_nm": ("nm", lambda x: number(x) and int(x) == x and x > 0),
                 "single_polarity_rule": (None, lambda x: x == "both_methods_unique")}
    for key in ("primary_is", "channel_id", "is_channel_id", "assignment_reference"):
        contracts[key] = (None, _identifier)

    def fields(task_id, field, method, scope):
        if task_id == "known_target" and field in {"targets", "requested_wavelength_nm"}:
            targets = method.get("targets")
            if (rows(targets) and all(_identifier(t.get("target_id")) for t in targets) and
                    len({t["target_id"] for t in targets}) == len(targets)):
                for t in sorted(targets, key=lambda t: t["target_id"]):
                    keys = (("primary_is", "channel_id", "is_channel_id", "assignment_reference",
                             "rt_window_min", "is_rt_window_min") if field == "targets" else
                            ("requested_wavelength_nm",) if field in t else ())
                    for key in keys:
                        if not contracts[key][1](t.get(key)):
                            yield t, key, {**scope, "target_id": t["target_id"]}
                return
        if task_id == "candidate_comparison" and field in {"structures", "ions"}:
            field = "mass_groups"
        if field in contracts:
            yield method, field, scope

    done = set()
    round_no = 3
    while True:
        problems = validated()
        blocked, requests = [], {}
        for scope, field, reason in problems:
            tid = scope.get("task_id")
            if tid in tasks:
                method = tasks[tid]["method"]
            elif tid == "feature_tracking" and "structure_hypothesis" in tasks:
                method = tasks["structure_hypothesis"]["method"].setdefault("tracking", {})
            else:
                blocked.append((scope, field, reason))
                continue
            # Source validation, role/mapping errors and unsupported settings require edits to declarations.
            candidates = list(fields(tid, field, method, scope))
            if not candidates:
                blocked.append((scope, field, reason))
            for owner, target, local in candidates:
                key = jcs([local, target])
                requests.setdefault(key, (owner, target, local, set()))[3].add(reason)
        applied = False
        for key, (owner, field, scope, reasons) in sorted(requests.items()):
            unit, check = contracts[field]
            if key in done:
                continue
            done.add(key)
            value = answers.ask("science." + field, scope, [], custom=lambda a: (
                a.get("unit") == unit and check(a.get("value"))), round_no=round_no,
                prompt=field + (f" [{unit}]" if unit else "") + " — " + " / ".join(sorted(reasons)))
            if value is not None:
                owner[field] = copy.deepcopy(value)
                applied = True
        if not applied:
            for scope, field, reason in blocked:
                issue("method.invalid", jcs([scope, field, reason]))
            for key, (_, field, scope, reasons) in requests.items():
                qid = _question("science." + field, scope, [])["question_id"]
                if qid in answers.values:
                    issue("method.answer_failed_validation", jcs([scope, field, sorted(reasons)]))
            return
        round_no += 1


def preflight(sheet, roots, release, *, sheet_path=None, method_validator=None):
    issues = []
    def issue(code, detail):
        issues.append({"code": code, "detail": str(detail)})

    sheet = normalize(copy.deepcopy(sheet))
    if not isinstance(sheet, dict):
        raise ValueError("task sheet must be a JSON object")
    lists = ("tasks", "sources", "injections", "method_refs", "representative_injections", "questions",
             "boundary_overrides")
    for k in lists:
        if k not in sheet:
            sheet[k] = []
        if not isinstance(sheet[k], list) or not all(isinstance(x, dict) for x in sheet[k]):
            issue("sheet.list_shape", k)
            sheet[k] = []
    batch, status = sheet.get("batch_id"), sheet.get("status")
    if sheet.get("schema_version") != "2.0.0":
        issue("sheet.schema_version", "expected 2.0.0")
    if not _identifier(batch):
        issue("sheet.batch_id", "supply a stable batch anchor")
    if status not in {"draft", "frozen"}:
        issue("sheet.status", "expected draft or frozen")
    if not (_identifier(sheet.get("revision")) or type(sheet.get("revision")) is int and sheet["revision"] >= 1):
        issue("sheet.revision", "supply analysis revision")
    r_id = release.get("release_id")
    r_hash = release.get("release_sha256", release.get("sha256"))
    r_ref = sheet.get("skill_release")
    if (not isinstance(r_ref, dict) or not _identifier(r_id) or not isinstance(r_hash, str)
            or not SHA.fullmatch(r_hash) or r_ref.get("release_id") != r_id or r_ref.get("sha256") != r_hash):
        issue("release.mismatch", "the task sheet must identify the exact installed release")
    sources, attachments, declared = {}, {}, set()
    for row in sheet["sources"]:
        sid = row.get("source_id")
        if not _identifier(sid) or sid in declared:
            issue("source.duplicate_or_missing_id", sid)
            continue
        declared.add(sid)
        try:
            data = _scientific_ref(row, sources, sheet_path, roots)
            sources[sid] = data
            if data["kind"] not in {"raw", "trace_export"} and Path(data["path"]).suffix.lower() == ".json":
                attachments[sid] = load_json(data["path"])
        except (ValueError, OSError, KeyError, TypeError) as exc:
            issue("source.invalid", f"{sid}: {exc}")
    request = sheet.get("original_request")
    original_digest = None
    if request is not None:
        try:
            path = source_path(roots, request)
            if path.suffix.lower() not in {".txt", ".md"} or (sheet_path and path == Path(sheet_path).resolve()):
                raise ValueError("expected independent original request text")
            original_digest = file_sha256(path)
            if original_digest != request.get("sha256"):
                raise ValueError(f"request checksum mismatch; observed {original_digest}")
        except (AttributeError, TypeError, ValueError, OSError) as exc:
            issue("request.invalid", exc)
    tasks = {}
    for row in sheet["tasks"]:
        tid = row.get("task_id")
        if not _identifier(tid) or tid not in TASKS or tid in tasks:
            issue("task.invalid_or_duplicate", tid)
            continue
        tasks[tid] = copy.deepcopy(row)
        if not _identifier(row.get("research_question")):
            issue("task.research_question", tid)
        auth = row.get("source_ids")
        if not isinstance(auth, list) or any(not _identifier(s) or s not in sources for s in auth) or len(set(auth)) != len(auth):
            issue("task.source_refs", tid)
    if not tasks:
        issue("task.required", "select a research task")
    refs = _Answers(sheet["questions"], issue, sources, r_id)
    by_id, ids, persistent_sources = {}, set(), set()
    study = sheet.get("study_namespace", batch)
    for original in sheet["injections"]:
        row = copy.deepcopy(original)
        iid, sample, sid = (row.get(k) for k in ("injection_id", "sample_id", "source_id"))
        if not all(_identifier(v) for v in (iid, sample, sid, row.get("acquisition_id"))) or iid in by_id:
            issue("injection.anchor", iid)
            continue
        src = sources.get(sid, {})
        if src.get("kind") not in {"raw", "trace_export"}:
            issue("injection.source", str(iid))
            continue
        if src["persistent_id"] in persistent_sources:
            issue("injection.reused_acquisition", sid)
        persistent_sources.add(src["persistent_id"])
        if row.get("role") not in ROLES:
            issue("injection.role", iid)
        if not isinstance(row.get("conditions"), dict):
            issue("injection.conditions", iid)
            row["conditions"] = {}
        if row.get("selected") is not None and type(row["selected"]) is not bool:
            issue("injection.selected_type", iid)
        if not _reference(row.get("mapping_ref"), sources, r_id):
            issue("injection.mapping_ref", iid)
        for k in ("selection_ref",):
            if row.get(k) and not _reference(row[k], sources, r_id):
                issue("injection.selection_ref", iid)
        for k in ("repeat_group", "technical_repeat_group", "independent_reaction_id"):
            if row.get(k) is not None and not _identifier(row[k]):
                issue("injection.repeat_identity", iid)
                row.pop(k)
        row["stable_injection_id"] = stable_id("injection_id", {"source_id": src["persistent_id"], "injection_anchor": iid})
        row["stable_sample_id"] = stable_id("sample_id", {"study_namespace": study, "declared_sample_anchor": sample})
        try:
            condition_key = _factors(row["conditions"])
        except ValueError as exc:
            issue("injection.factor_units", f"{iid}: {exc}")
            condition_key = row["conditions"]
        row["stable_condition_id"] = stable_id("condition_id", {"study_namespace": study,
                                               "unit_normalized_factor_assignments": condition_key})
        if row["stable_injection_id"] in ids:
            issue("injection.identity_collision", iid)
        ids.add(row["stable_injection_id"])
        by_id[iid] = row
    if not by_id:
        issue("injection.required", "register each acquisition")
    for tid, task in tasks.items():
        if not _scoped(task.get("scope"), batch, tasks, by_id):
            issue("task.scope", tid)
        if isinstance(task.get("source_ids"), list) and all(_identifier(s) for s in task["source_ids"]):
            task["source_ids"].sort()
    injected = list(by_id.values())
    _select(injected, refs, batch, issue)
    order = [r.get("display_order") for r in injected]
    if any(v is not None for v in order):
        if not all(type(v) is int and v >= 1 for v in order) or len(set(map(str, order))) != len(order):
            issue("injection.display_order", "supply a complete, unique positive display order")
        else:
            injected.sort(key=lambda row: row["display_order"])
    else:
        injected.sort(key=_well_key)
    methods, params = _methods(sheet["method_refs"], tasks, attachments, sources, release, batch, by_id, issue)
    undeclared = set()
    for tid, t in tasks.items():
        inline = t.get("method", t.get("scope", {}).get("method") if isinstance(t.get("scope"), dict) else None)
        if tid in params and isinstance(inline, dict):
            try:
                params[tid] = _combine_method(params[tid], inline)
            except ValueError as exc:
                issue("method.conflicting_declarations", f"{tid}: {exc}")
        elif tid in params and inline is not None:
            issue("method.parameters", tid)
        if tid not in params and inline is None:
            undeclared.add(tid)
            if not any(i["code"].startswith("method.") for i in issues):
                inline = refs.ask("supply_task_method", {"batch_id": batch, "task_id": tid}, [],
                                  custom=lambda a: not a.get("unit") and isinstance(a.get("value"), dict)
                                  and all(_identifier(a["value"].get(k)) for k in ("method_id", "method_version")),
                                  prompt="请提供本任务已确认的方法及版本、参数与依据。")
                if inline is not None:
                    undeclared.remove(tid)
        value = params.get(tid, inline or {})
        if not isinstance(value, dict):
            issue("method.parameters", tid)
            value = {}
        t["method"] = copy.deepcopy(value)
        _method_questions(t, refs, batch, issue)
    if method_validator and not issues and not undeclared:
        _science_questions({**sheet, "injections": injected}, tasks, attachments, method_validator, refs, issue)
    final_selections_known = not any(q["rule_id"] == "select_final_injection" and qid not in refs.values
                                     for qid, q in refs.generated.items())
    reps = (_representatives(sheet, tasks, injected, refs, sources, r_id, issue)
            if final_selections_known else [])
    for row in sheet["boundary_overrides"]:
        scope = row.get("scope")
        if (not _scoped(scope, batch, tasks, by_id) or not scope.get("injection_id") or not scope.get("channel_id")
                or not _reference(row.get("reference"), sources, r_id) or not _boundaries_valid(row)):
            issue("boundary.invalid", str(scope))
    refs.finish()
    source_projection = [{k: v for k, v in row.items() if k not in
                          {"root_id", "relative_path", "path", "registered_members", "local_members"}}
                         for row in sources.values()]
    projection = {k: v for k, v in sheet.items() if k not in
                  {*lists, "original_request", "_template", "skill_release", "status"}}
    projection["tasks"] = sorted(({**r, "source_ids": sorted(r.get("source_ids", []))}
                                  if isinstance(r.get("source_ids"), list) and all(isinstance(s, str) for s in r["source_ids"])
                                  else r for r in sheet["tasks"]), key=jcs)
    projection.update({"sources": sorted(source_projection, key=jcs), "injections": sorted(sheet["injections"], key=jcs),
                       "original_request_sha256": original_digest})
    for k in ("method_refs", "boundary_overrides", "representative_injections"):
        projection[k] = sorted(sheet[k], key=jcs)
        if len({jcs(r) for r in projection[k]}) != len(projection[k]):
            issue(k + ".duplicate", "duplicate declaration")
    resolved = [refs.values[k] for k in sorted(refs.values)]
    projection["answers"] = [{k: v for k, v in row.items() if row["mode"] == "custom" or
                              k in {"question_id", "scope", "mode", "option_id", "confirmation_ref"}} for row in resolved]
    ordered_tasks = [tasks[tid] for tid in TASKS if tid in tasks]
    decision = {"batch_id": stable_id("batch_id", {"study_namespace": study,
                "declared_batch_anchor_or_sorted_logical_sample_anchors": batch}),
                "injections": injected, "tasks": ordered_tasks, "method_refs": methods, "answers": resolved,
                "representative_injections": reps, "boundary_overrides": projection["boundary_overrides"]}
    effective = {**sheet, "tasks": ordered_tasks, "injections": injected}
    return {"ready": status == "frozen" and not issues, "issues": sorted(issues, key=jcs),
            "questions": sorted(refs.generated.values(), key=lambda q: (q["round"], q["rule_id"], q["question_id"])),
            "resolved_answers": resolved, "sources": sources, "injections": injected, "methods": methods,
            "attachments": attachments, "effective_sheet": effective, "decision": decision, "input_projection": projection,
            "input_sha256": digest("input", projection) if not issues else None}
