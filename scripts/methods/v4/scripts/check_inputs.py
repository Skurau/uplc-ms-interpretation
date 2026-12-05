"""Check a UPLC-MS manifest and report which conclusions its inputs support."""

import argparse
import json
import math
from pathlib import Path
import re

TASK_QUESTION = "想比较理论目标的底物范围或添加剂信号、定量已知产物、追踪未知峰，还是推断结构并选样？"
SCOPE_QUESTION = ("未知峰筛查要搜索哪个名义 m/z 范围或哪些采集通道？请登记 functions 中的 "
                  "discover_nominal 或具体通道；如只看每个全扫描函数至多三个代表离子，请明确确认。")

def text(value):
    return value.strip() if isinstance(value, str) else ""


def identified(record):
    return isinstance(record, dict) and any(
        text(record.get(key)) for key in ("smiles", "formula", "structure_ref")
    )


def default_task(batch):
    """An ion registration supports a candidate search without quantitative reference material."""
    from candidate_comparison import registered_masses
    from screen_targets import same_compound
    samples = [s for s in batch.get("samples", []) if isinstance(s, dict)]
    reactions = batch.get("reactions") or {}
    runs = [s for s in samples if s.get("role", "reaction") == "reaction"]
    standards = [s for s in samples if s.get("role") == "standard"]
    has_ions = False
    for run in runs:
        masses = registered_masses(batch, run, require_reaction=False)
        if not masses:
            continue
        has_ions = True
        reaction_id, method = run.get("reaction_id"), run.get("method_id")
        if not reaction_id:
            return "candidate_comparison"
        product = (reactions.get(reaction_id) or {}).get("product") or {}
        names = {reaction_id, *masses}
        references = {r["product"].get("reference_injection_id") for r in batch.get("reference_targets", [])
                      if r.get("method_id") == method and isinstance(r.get("product"), dict)
                      and (r.get("target_id") in names or reaction_id in (r.get("reaction_ids") or []))}
        supported = any(method and s.get("method_id") == method and (
            s.get("injection_id") in references or same_compound(s.get("reference_compound") or {}, product)
            or any(a.get("component") == "product" and a.get("target_id") in names for a in s.get("reference_for", [])))
            for s in standards)
        if not supported:
            return "candidate_comparison"
    linked = {text(s.get("reaction_id")) for s in runs} - {""}
    relevant = (reactions.get(key) for key in linked) if linked else reactions.values()
    if has_ions or batch.get("reference_targets") or any(isinstance(r, dict) and identified(r.get("product")) for r in relevant):
        return "known_target"


def missing_search_scope(batch, sample):
    path = Path(sample.get("path") or sample.get("data_file") or "")
    if not (sample.get("profile") or path.suffix.lower() == ".raw" or
            sample.get("format", batch.get("format")) in {"raw", "waters_raw"}):
        return False  # A supplied trace export already names its acquired channels.
    functions = sample.get("functions", batch.get("functions")) or []
    if functions:
        return not all(isinstance(f, dict) and any(f.get(key) for key in
                       ("discover_nominal", "masses", "wavelengths_nm", "transitions", "channel_indices")) for f in functions)
    return sample.get("representative_ions_confirmed", batch.get("representative_ions_confirmed")) is not True


def waters_dac_notice():
    try:
        import winreg
    except ImportError:
        return "Waters DAC 需要 Windows；当前环境无法调用此 COM 接口。"

    key = r"DACFunctionInfo.DACFunctionInfo\CLSID"
    for view in (winreg.KEY_WOW64_32KEY, winreg.KEY_WOW64_64KEY):
        try:
            with winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, key, 0, winreg.KEY_READ | view) as handle:
                if winreg.QueryValueEx(handle, "")[0]:
                    return "已检测到 Waters DAC 的注册记录，请用相应位数的读取器试读一针。"
        except OSError:
            continue
    return "未检测到可核实的 Waters DAC 注册记录。"


def inspect(manifest, base, *, compare_conditions=False, compare_additives=False,
            automatic=False, two_products=False):
    missing = []
    limits = []
    samples = manifest.get("samples")
    samples = samples if isinstance(samples, list) else []
    reactions = manifest.get("reactions")
    reactions = reactions if isinstance(reactions, dict) else {}
    task = manifest.get("task")
    if task is None or (isinstance(task, str) and not task.strip()):
        return {"status": "needs_clarification", "sample_records": len(samples),
                "missing": [{"scope": "batch", "item": "task", "action": TASK_QUESTION}],
                "limitations": [], "eligible_injections": []}
    if task not in ("known_target", "candidate_comparison", "feature_tracking", "structure_hypothesis"):
        raise ValueError("Unknown analysis task: " + str(task))
    discovery = task != "known_target"
    screen_responses = automatic and task == "known_target"

    def issue(findings, scope, item, action):
        findings.append({"scope": scope, "item": item, "action": action})

    layout = manifest.get("layout")
    if layout not in ("plate", "individual"):
        issue(missing, "batch", "layout", "说明按孔板还是按独立样品分析。")
    if not samples:
        issue(missing, "batch", "sample_mapping", "提供采集文件或进样 ID 与样品的对应关系；孔板另需板号和孔位。")

    seen_injections = set()
    affected = {}
    condition_levels = set()
    reaction_count = 0
    used_sources = set()
    slot_owners = {}
    reader_scopes = {}
    for index, sample in enumerate(samples, 1):
        if not isinstance(sample, dict):
            issue(missing, f"sample #{index}", "sample_mapping", "提供可核对的样品记录。")
            continue
        sample_id = text(sample.get("sample_id"))
        injection = text(sample.get("injection_id"))
        data_file = text(sample.get("data_file"))
        plate_id = text(sample.get("plate_id"))
        well = text(sample.get("well")).upper()
        reaction = text(sample.get("reaction_id"))
        from_directory = (sample.get("sample_id_source") == "filename" or "source_row" in sample
                          or "source_plate_cell" in sample)
        role = sample.get("role", "unknown" if from_directory else "reaction")
        scope = " / ".join(filter(None, (sample_id, injection, plate_id, well))) or f"sample #{index}"
        if role not in ("reaction", "blank", "reagent_blank", "substrate_blank", "standard", "qc"):
            issue(missing, scope, "role", "核对该进样是反应样品、空白、标准品还是质控。")
        if not sample_id or not injection:
            issue(missing, scope, "sample_mapping", "补充样品 ID 和可唯一关联的进样 ID；无法确认样品身份。")
        if injection:
            if injection in seen_injections:
                issue(missing, scope, "duplicate_injection", "核对重复进样 ID 和本次采用的采集记录。")
            seen_injections.add(injection)
        if layout == "plate" and (role == "reaction" or plate_id or well):
            match = re.fullmatch(r"([A-Z]+)0*([1-9][0-9]*)", well)
            if not (plate_id and match):
                issue(missing, scope, "plate_mapping", "补充板号及物理孔位（例如 Plate-01/A1）；暂停相应板级汇总。")
            else:
                slot = (plate_id, "".join(match.groups()))
                if slot in slot_owners:
                    issue(missing, scope, "duplicate_well", "核对同孔重复记录和正式进样，明确各自用途。")
                slot_owners[slot] = injection
        if not data_file:
            issue(missing, scope, "data_file", "提供 RAW 目录或带轴和单位的导出文件；暂无法读谱。")
        else:
            path = base / data_file
            export = text(sample.get("path"))
            numeric_input = base / export if export else path
            sample_scope = {"sample_numbers": [index]}
            if not (path.is_file() or path.is_dir()):
                if export and numeric_input.is_file():
                    issue(limits, sample_scope, "source_offline", "使用已登记的数值导出；原始采集文件当前无法在本机复核。")
                else:
                    issue(missing, sample_scope, "data_file", "无法访问采集文件，请核对 data_file 或提供可读副本。")
            if export and not numeric_input.is_file():
                issue(missing, sample_scope, "export_path", "无法访问指定的数值导出文件，请核对 path 或重新导出。")
                numeric_input = path
            if sample.get("format", manifest.get("format")) == "dac" and "profile" in sample:
                profile = text(sample.get("profile"))
                if not profile or not (base / profile).is_file():
                    issue(missing, sample_scope, "profile", "核对清单中声明的全扫描数值导出文件。")
            suffix = numeric_input.suffix.lower()
            fmt = sample.get("format", manifest.get("format"))
            if automatic and numeric_input.exists():
                supported = ((numeric_input.is_dir() and suffix == ".raw" and fmt in (None, "raw", "waters_raw")) or
                             (numeric_input.is_file() and (fmt == "dac" or fmt == "trace_csv"
                                                          or fmt is None and suffix == ".csv")))
                if not supported:
                    issue(missing, scope, "format", "请提供可读的 Waters RAW 目录、DAC 数值导出或带通道、时间和强度的 trace_csv。")
            if numeric_input.exists() and suffix in (".raw", ".d", ".wiff", ".wiff2"):
                kind = "waters" if suffix == ".raw" and numeric_input.is_dir() else "vendor"
                reader_scopes.setdefault(kind, []).append(index)
            record_key = "" if automatic else text(sample.get("record_key"))
            sources = {(p.resolve(), record_key) for p in (path, numeric_input)}
            if used_sources.intersection(sources):
                issue(missing, scope, "duplicate_source", "核对是否重复使用同一进样；合并导出应给出具体记录键。")
            used_sources.update(sources)
        if not text(sample.get("method_id")):
            if (screen_responses or compare_conditions or task == "candidate_comparison" or sample.get("reference_for")
                    or automatic and discovery and len(samples) > 1):
                issue(missing, scope, "method_id", "请核实该针的采集方法 ID，以关联参照和可比较的进样。")
            elif discovery:
                issue(limits, scope, "method_id", "可清点单针峰；跨针匹配前须核对采集方法。")
        if role == "reaction":
            reaction_count += 1
            if compare_conditions:
                from track_features import sample_conditions
                values = sample_conditions(sample, reactions)
                factors = {k: v for k, v in values.items() if k != "substrate_id"}
                if compare_additives:
                    factors = {k: v for k, v in factors.items() if k in {"additive", "additives"}}
                if not factors or any(v in (None, "") for v in factors.values()):
                    item = "additive" if compare_additives else "conditions"
                    issue(missing, scope, item, "请提供与该反应进样对应的待比较条件及适用单位。")
                else:
                    condition_levels.add(json.dumps(factors, sort_keys=True, ensure_ascii=False))
        if discovery:
            if task == "candidate_comparison" and role == "reaction" and not reaction:
                issue(missing, scope, "reaction_mapping", "补充该进样对应的反应编号，再比较该反应的登记目标离子。")
            if task in {"feature_tracking", "structure_hypothesis"} and (data_file or sample.get("path")) and missing_search_scope(manifest, sample):
                issue(missing, scope, "mass_search_scope", SCOPE_QUESTION)
            if role == "reaction":
                context = reactions.get(reaction)
                reaction_conditions = context.get("conditions") if isinstance(context, dict) else None
                if task == "candidate_comparison":
                    from candidate_comparison import registered_masses
                    targets = registered_masses(manifest, sample)
                    standard = context.get("internal_standard") if isinstance(context, dict) else None
                    if isinstance(standard, dict) and "rt_window_min" in standard:
                        bounds = standard["rt_window_min"]
                        if not (isinstance(bounds, list) and len(bounds) == 2
                                and all(type(v) in (int, float) and math.isfinite(v) for v in bounds)
                                and 0 <= bounds[0] < bounds[1]):
                            issue(missing, scope, "internal_standard.rt_window_min",
                                  "请核实本批内标保留时间窗，以分钟登记从小到大的两个非负边界。")
                    if reaction and not targets:
                        issue(missing, scope, "candidate_target_ions", "登记该反应理论目标的离子极性和 m/z，并核实底物映射。")
                    elif any(len(masses) > 1 for ions in targets.values() for masses in ions.values()):
                        issue(missing, scope, "candidate_target_ions", "同一目标和极性登记了多个质量，请核对离子或区分目标。")
                if not compare_conditions and not any(isinstance(v, dict) and v for v in (sample.get("conditions"), reaction_conditions)):
                    issue(limits, scope, "conditions", "保留逐峰观测；该针的条件比较待补条件及单位。")
                if task == "structure_hypothesis":
                    substrates = context.get("substrates") if isinstance(context, dict) else None
                    if not isinstance(substrates, list) or not substrates or not all(
                        identified(compound) for compound in substrates
                    ):
                        issue(missing, scope, "substrates", "请补充该针对应的反应编号和底物结构，以评估反应来源的假说。")
            continue
        if role in ("blank", "reagent_blank", "substrate_blank", "standard", "qc"):
            continue
        if not reaction:
            issue(missing, scope, "reaction_mapping", "说明该样品对应的反应及目标。")
        else:
            affected.setdefault(reaction, []).append(scope)

    for kind, scopes in reader_scopes.items():
        if kind == "waters":
            notice = waters_dac_notice() + " 若为 Waters RAW，请用 MassLynx/DAC 或兼容读取器导出。"
        else:
            notice = "该厂商原始格式需要与仪器和文件版本相符的读取软件或 SDK。"
        issue(limits, {"sample_numbers": scopes}, "vendor_reader",
              notice + " 若缺少可用读取器，可在仪器工作站导出带时间轴、通道、强度及单位的数值数据后继续。")

    for reaction_id, scopes in affected.items():
        reaction = reactions.get(reaction_id)
        scope = {"reaction": reaction_id, "samples": scopes}
        if not isinstance(reaction, dict):
            reaction = {}
        if not identified(reaction.get("product")):
            issue(missing, scope, "product_identity", "补充目标产物结构引用、分子式或 SMILES；目标归属暂待核对。")
        substrates = reaction.get("substrates")
        if not isinstance(substrates, list) or not substrates:
            issue(missing, scope, "substrates", "列出底物及其结构引用、分子式或 SMILES；底物证据和选择性受限。")
        else:
            for number, compound in enumerate(substrates, 1):
                if not identified(compound):
                    issue(missing, scope, f"substrate_{number}_identity", "补充该底物的结构引用、分子式或 SMILES。")
        standard = reaction.get("internal_standard")
        status = standard.get("status") if isinstance(standard, dict) else None
        if status == "none":
            issue(limits, scope, "internal_standard_not_used", "已注明未加内标；可复核独立峰，不计算内标响应比。")
        elif status != "used" or not (text(standard.get("name")) or identified(standard)):
            issue(missing, scope, "internal_standard", "说明实际内标身份及主内标，或明确未加；响应比暂留空。")

    if compare_conditions and len(condition_levels) < 2 and not any(m["item"] in {"additive", "conditions"} for m in missing):
        issue(missing, "batch", "condition_levels", "请提供至少两个不同条件及各自对应的反应进样，或明确改为单条件检出。")
    if samples and not reaction_count and task in {"candidate_comparison", "known_target", "structure_hypothesis"}:
        issue(missing, "batch", "reaction_mapping", "没有登记反应进样，请核对样品角色及反应映射。")
    if screen_responses and reaction_count and not missing:
        from screen_targets import COMPONENTS, registered_targets
        samples_by_id = {s["injection_id"]: s for s in samples}
        try:
            targets = registered_targets(manifest)
        except (KeyError, TypeError, ValueError) as exc:
            issue(missing, "batch", "reference_targets", f"请核实参照的目标、方法和进样编号（{exc}）。")
            targets = []
        for sample in samples:
            if sample.get("role", "reaction") != "reaction":
                continue
            method = sample["method_id"]
            applicable = [t for t in targets if t["method_id"] == method
                          and ("reaction_ids" not in t or sample.get("reaction_id") in t["reaction_ids"])]
            need = set()
            for target in applicable:
                for component in COMPONENTS:
                    anchor = target.get(component) or {}
                    ref = samples_by_id.get(anchor.get("reference_injection_id"), {})
                    if ref.get("method_id") != method or ref.get("role") != "standard":
                        need.add(component)
            if not applicable or need:
                names = "、".join({"product": "产物", "internal_standard": "内标"}[k] for k in COMPONENTS
                                  if not applicable or k in need)
                issue(missing, sample["injection_id"], "reference_targets",
                      f"该方法的面积比分析需要可对应到目标的{names}参照进样。请登记参照编号和归属，或明确其他分析目的。")
        if two_products and len({t["target_id"] for t in targets}) < 2:
            issue(missing, "batch", "product_count", "请明确两类产物各自的目标 ID 和对应参照。")
    result = {"sample_records": len(samples), "missing": missing, "limitations": limits}
    if discovery:
        result["task"] = task
        result["eligible_injections"] = [] if missing else [s["injection_id"] for s in samples]
        if any(item["item"] == "mass_search_scope" for item in missing):
            result.update(status="needs_clarification", clarification=SCOPE_QUESTION)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.manifest.read_text(encoding="utf-8-sig"))
        if not isinstance(data, dict):
            raise ValueError("The manifest must be a JSON object.")
        result = inspect(data, args.manifest.resolve().parent)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"{exc}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return int(bool(result["missing"]))


if __name__ == "__main__":
    raise SystemExit(main())
