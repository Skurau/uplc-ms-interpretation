"""Single entry point for intake, analysis, correction, rendering and verification."""
import argparse
import json
import os
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from runtime import ROOT, VERSION, bootstrap, checked_release, dump, environment_profile, font_profile, local_machine, sha, waters_profile

bootstrap()
from acquisition import raw_plan, read_sources
from audit import array_projection, compare, deliverable_hashes, difference, numbers, science_projection, verify_seal
from canonical import digest, load_json
from intake import preflight


def bindings(items):
    result = {}
    for item in items:
        name, separator, value = item.partition("=")
        if not name or not separator or not value or name in result:
            raise ValueError("use --root logical_id=directory once per root")
        result[name] = Path(value).resolve(strict=True)
    return result


def snapshot(path, sheet, state, issues):
    data = {"kind": "uplc-ms-2-preflight", "batch_id": sheet.get("batch_id"), "status": sheet.get("status"),
            "issues": issues, "questions": state["questions"], "resolved_answers": state["resolved_answers"],
            "effective_tasks": state["effective_sheet"]["tasks"],
            "representative_injections": state["decision"]["representative_injections"]}
    publish_diagnostic(path, data)
    return data


def publish_diagnostic(path, record):
    if path.exists() and (not path.is_file() or load_json(path).get("kind") != "uplc-ms-2-preflight"):
        raise ValueError("diagnostic destination is occupied")
    from tempfile import NamedTemporaryFile
    with NamedTemporaryFile(dir=path.parent, delete=False) as file:
        tmp = Path(file.name)
    try:
        dump(tmp, record)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def method_issues(sheet, state):
    from science import method_problems
    issues = list(state["issues"])
    if not issues:
        for problem in method_problems(sheet, state["attachments"]):
            issues.append(problem if isinstance(problem, dict) else {"code": "method.invalid", "detail": str(problem)})
    for inj in state["injections"]:
        if inj.get("selected") and state["sources"][inj["source_id"]]["kind"] == "raw":
            try:
                raw_plan(sheet, state, inj)
            except (TypeError, ValueError, KeyError) as exc:
                issues.append({"code": "raw.functions", "detail": str(exc)})
    return issues


def save_inputs(folder, sheet, sheet_path, state, roots):
    from intake import source_path
    folder.mkdir(parents=True)
    shutil.copyfile(sheet_path, folder / "task-sheet.json")
    mapping = []
    for sid, source in sorted(state["sources"].items()):
        item = {k: v for k, v in source.items() if k not in {"path", "local_members"}}
        if source["kind"] not in {"raw", "trace_export"} or sheet.get("package_originals") is True:
            name = digest("input-copy", sid)[:24] + Path(source["path"]).suffix
            dest = folder / "attachments" / name
            dest.parent.mkdir(exist_ok=True)
            if Path(source["path"]).is_dir():
                shutil.copytree(source["path"], dest)
            else:
                shutil.copyfile(source["path"], dest)
            item["archived_copy"] = dest.relative_to(folder).as_posix()
        mapping.append(item)
    if sheet.get("original_request"):
        path = source_path(roots, sheet["original_request"])
        shutil.copyfile(path, folder / ("original-request" + path.suffix))
    dump(folder / "sources.json", mapping)
    dump(folder / "injections.json", state["injections"])


def previous_cache(previous, release, sheet):
    change = sheet.get("correction")
    if change and (not isinstance(change, dict) or not all(change.get(k) for k in
            ("previous_result_sha256", "reason", "reference", "affected", "kind")) or
            not all(k in change for k in ("old_value", "new_value")) or change["kind"] not in {"report", "science"}):
        raise ValueError("incomplete correction record")
    if not previous:
        return {}, None
    receipt = verify_seal(previous)
    old = load_json(previous / "reproduce/inputs/task-sheet.json")
    change = sheet.get("correction", {})
    if (old.get("batch_id") != sheet.get("batch_id") or receipt["release_sha256"] != release["release_sha256"]
            or change.get("previous_result_sha256") != receipt["result_sha256"]
            or not all(change.get(k) for k in ("reason", "reference", "affected", "kind"))
            or not all(k in change for k in ("old_value", "new_value"))):
        raise ValueError("correction lacks a matching parent, source, reason, old/new values or affected objects")
    if change["kind"] == "science" and old["revision"] == sheet["revision"]:
        raise ValueError("scientific correction requires a new revision")
    if change["kind"] == "report":
        excluded = {"language", "report_language", "report_revision", "correction", "_template"}
        if ({k:v for k,v in sheet.items() if k not in excluded} !=
            {k:v for k,v in old.items() if k not in excluded} or not sheet.get("report_revision")
            or sheet.get("report_revision") == old.get("report_revision")):
            raise ValueError("report-only revision changed scientific input or did not advance report_revision")
    elif change["kind"] != "science":
        raise ValueError("expected correction kind science or report")
    return load_json(previous / "reproduce/results/read-cache.json"), receipt


def seal(stage, args, sheet, state, release, roots, projections, science, curves, memo, diagnostics, previous):
    from reporting import render_reports
    rep = stage / "reproduce"
    results = rep / "results"
    save_inputs(rep / "inputs", sheet, args.sheet, state, roots)
    dump(rep / "method/decision-lock.json", state["decision"])
    shutil.copyfile(ROOT / "release.json", rep / "method/release.json")
    shutil.copyfile(ROOT / "assets/field-dictionary.json", rep / "method/field-dictionary.json")
    (rep / "method/corrections").mkdir(exist_ok=True)
    if sheet.get("correction"):
        change = sheet["correction"]
        if previous:
            old_folder = args.previous / "reproduce/method/corrections"
            shutil.copytree(old_folder, rep / "method/corrections", dirs_exist_ok=True)
            if change["kind"] == "science":
                from lineage import build_lineage
                old_science = load_json(args.previous / "reproduce/results/science-records.json")
                old_sheet = load_json(args.previous / "reproduce/inputs/task-sheet.json")
                lineage = build_lineage(old_science, science, {**change, "prior_version": old_sheet["revision"],
                                                              "analysis_version": sheet["revision"]})
                dump(rep / "method/corrections" / (digest("correction", change) + "-lineage.json"), lineage)
        dump(rep / "method/corrections" / (digest("correction", change) + ".json"), change)
    dump(results / "science-records.json", science)
    dump(results / "traces.json", curves)
    dump(results / "read-cache.json", memo)
    dump(results / "acquisition.json", diagnostics)
    dump(results / "local-source-audit.json", {k: v.get("local_members") for k, v in state["sources"].items()
                                               if v.get("local_members") is not None})
    hashes = {s + "_sha256": digest(s, v) for s, v in projections.items()}
    hashes["release_sha256"] = release["release_sha256"]
    dictionary = load_json(ROOT / "assets/field-dictionary.json")
    rendered = render_reports(stage, state["effective_sheet"], science, hashes, dictionary)
    projections["layout"] = rendered["layout"]
    for key, obj in projections.items():
        dump(results / (key + "-projection.json"), obj)
    hashes.update({k: rendered[k] for k in ("layout_sha256", "result_sha256")})
    if hashes["input_sha256"] != state["input_sha256"] or hashes["layout_sha256"] != digest("layout", projections["layout"]):
        raise ValueError("renderer or input projection digest mismatch")
    dump(results / "evidence-to-pages.json", rendered["evidence_pages"])
    dump(results / "artifact-self-check.json", rendered["self_check"])
    (rep / "reproduce.md").write_text(
        "# 从原始材料复算\n\n使用 method/release.json 所指的同一技能包和运行环境。从 inputs/task-sheet.json 读取已确认输入。"
        "按 inputs/sources.json 中的逻辑 root_id、相对路径及 SHA-256 重新绑定原始资料。"
        "在一个空输出位置运行技能目录中的以下命令，按实际根目录重复 --root。\n\n"
        + "    python scripts/run.py run --sheet <本目录>/inputs/task-sheet.json --root raw_data=<数据根> "
          "--root attachments=<附件根> --out <新目录>\n\n"
        + "更正版本可选用已核对的本机前版缓存，参数及独立重建规则见技能的运行说明。"
          "用 verify 回读封存文件，用 compare 核对七项完整摘要及首个差异。两台机器独立建立决定锁。\n", encoding="utf-8")
    receipt = {**hashes, "qualification": "qualification_pending", "machine": local_machine(),
               "release_id": VERSION, "science_scope": sorted({r["kind"] for r in state["sources"].values()
                                                               if r["kind"] in ("raw", "trace_export")}),
               "file_sha256": deliverable_hashes(stage)}
    dump(results / "receipt.json", receipt)
    verify_seal(stage)
    return receipt


def run(args):
    from science import analyze
    release = checked_release()
    sheet = load_json(args.sheet)
    roots = bindings(args.root)
    dest = args.out.resolve()
    if (dest.is_relative_to(ROOT) or dest in ROOT.parents
            or any(p.suffix.lower() == ".raw" for p in (dest, *dest.parents))):
        raise ValueError("choose an independent output directory outside the package and RAW")
    dest.parent.mkdir(parents=True, exist_ok=True)
    diag = dest.with_name(dest.name + ".preflight.json")
    trial = dest.with_name(dest.name + ".trial.json")
    trial_pdf = dest.with_name(dest.name + ".trial.pdf")
    from science import method_problems
    state = preflight(sheet, roots, release, sheet_path=args.sheet, method_validator=method_problems)
    effective = state["effective_sheet"]
    issues = method_issues(effective, state)
    if issues:
        snapshot(diag, sheet, state, issues)
        return {"status": "preflight_blocked", "issues": len(issues), "diagnostics": str(diag)}, 2
    if dest.exists() and any(dest.iterdir()):
        old = verify_seal(dest)
        if old["input_sha256"] == state["input_sha256"] and old["release_sha256"] == release["release_sha256"]:
            return {"status": "already_sealed", "result_sha256": old["result_sha256"]}, 0
        raise ValueError("output belongs to another input or release; use a new output directory")
    actual = environment_profile()
    raw = any(s["kind"] == "raw" for s in state["sources"].values())
    mismatch = difference(release["compute_profile"], actual)
    if raw and (not release["waters_reader"] or waters_profile() != release["waters_reader"]):
        mismatch = "waters_reader"
    if mismatch:
        snapshot(diag, sheet, state, [{"code":"outside_profile", "detail": mismatch}])
        return {"status":"outside_profile", "first_field":mismatch, "diagnostics":str(diag)}, 2
    cache, previous = previous_cache(args.previous, release, sheet)
    if previous:
        prev = load_json(args.previous / "reproduce/results/science-records.json")
        state["prior_peak_extraction"] = prev["support"]["peak_extraction"]
    if trial.exists():
        prior = load_json(trial)
        if (prior.get("kind") == "uplc-ms-2-trial" and prior.get("release_sha256") == release["release_sha256"]
                and prior.get("integrity") == digest("trial", [prior.get("cache"), prior.get("trial_results")])):
            cache.update(prior["cache"])
            state.setdefault("prior_peak_extraction", []).extend(prior["trial_results"]["support"]["peak_extraction"])
        else:
            raise ValueError("unrecognized or damaged trial cache")
    if sheet["status"] == "draft":
        report = snapshot(diag, sheet, state, [])
        ids = {i for rep in report["representative_injections"] for i in rep["injection_ids"]}
        if ids:
            from reporting import render_trial
            representatives = [i for i in state["injections"] if i["injection_id"] in ids]
            curves, errors, _, memo, _ = read_sources(effective, state, release, representatives, cache)
            state["read_errors"] = errors
            preview = analyze(effective, {**state, "injections": representatives}, curves)
            memo = {k:list(v) for k,v in memo.items()}
            report["trial_pdf"] = str(trial_pdf)
            report["trial_review"] = render_trial(trial_pdf, effective, preview)
            dump(trial, {"kind":"uplc-ms-2-trial", "release_sha256":release["release_sha256"],
                         "cache":memo, "integrity":digest("trial", [memo,preview]), "trial_results":preview})
            report["trial"] = str(trial)
            publish_diagnostic(diag, report)
        return {"status":"draft", "diagnostics":str(diag)}, 0
    if sheet["status"] != "frozen" or not state["ready"]:
        raise ValueError("unresolved preflight")
    curves, errors, inventory, memo, reused = read_sources(effective, state, release, cached=cache)
    state["read_errors"] = errors
    if previous and sheet["correction"]["kind"] == "report":
        science = load_json(args.previous / "reproduce/results/science-records.json")
    else:
        science = analyze(effective, state, curves)
    scientific = science_projection(science)
    support = science["support"]
    state["decision"]["derived"] = {
        "normalization": support.get("normalization", []), "calibration": support.get("calibration", []),
        "peaks": [{"injection_id": r["injection_id"], "channel_id": r["channel_id"], "family": r["family"],
                   "target_id": r.get("target_id"), "peaks": [
                       {k:p.get(k) for k in ("peak_id", "apex_coordinate", "left_coordinate", "right_coordinate",
                                             "left_baseline", "right_baseline", "area_flags", "boundary_override")}
                       for p in r.get("peaks", [])]} for r in support.get("peak_extraction", [])],
        "evidence": [{k:e.get(k) for k in ("evidence_id","task_id","subjects")} for e in science["evidence"]],
    }
    projections = {"input": state["input_projection"], "decision": numbers(state["decision"]),
                   "arrays": array_projection(curves, state, inventory), "science": scientific}
    if font_profile() != release["fonts"]:
        record = snapshot(diag, sheet, state, [{"code":"layout_unverified", "detail":"font file differs"}])
        record["science_records"] = science
        publish_diagnostic(diag, record)
        return {"status":"layout_unverified", "diagnostics":str(diag)}, 2
    with TemporaryDirectory(dir=dest.parent, prefix=".uplcms-build-") as temp:
        stage = Path(temp) / "delivery"
        stage.mkdir()
        try:
            receipt = seal(stage, args, sheet, state, release, roots, projections, science, curves, memo,
                           {"sources":inventory, "read_errors":errors, "reused_reads":reused}, previous)
        except Exception as exc:
            record = snapshot(diag, sheet, state, [{"code":"delivery_failed", "detail":str(exc)}])
            record["science_records"] = science
            publish_diagnostic(diag, record)
            raise
        if dest.exists():
            dest.rmdir()  # An existing directory must still be empty at publication.
        stage.rename(dest)
    if trial.is_file() and trial_pdf.is_file() and load_json(trial).get("kind") == "uplc-ms-2-trial":
        from pypdf import PdfReader
        if PdfReader(str(trial_pdf)).metadata.get("/Subject") == "uplc-ms/representative-trial-v1":
            trial_pdf.unlink()
    for path, kind in ((diag, "uplc-ms-2-preflight"), (trial, "uplc-ms-2-trial")):
        if path.is_file() and load_json(path).get("kind") == kind:
            path.unlink()
    return {"status":"qualification_pending", "result_sha256":receipt["result_sha256"], "output":str(dest)}, 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    r = commands.add_parser("run")
    r.add_argument("--sheet", type=Path, required=True)
    r.add_argument("--root", action="append", default=[])
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--previous", type=Path)
    commands.add_parser("release")
    v = commands.add_parser("verify")
    v.add_argument("output", type=Path)
    c = commands.add_parser("compare")
    c.add_argument("left", type=Path)
    c.add_argument("right", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "run":
            result, code = run(args)
        elif args.command == "compare":
            result = compare(args.left, args.right)
            code = int(result.get("qualification") == "different")
        elif args.command == "verify":
            result = verify_seal(args.output)
            result = {k:v for k,v in result.items() if k.endswith("_sha256") and k != "file_sha256"} | {"status":"verified"}
            code = 0
        else:
            release = checked_release()
            result, code = {k:release[k] for k in ("release_id","release_sha256","qualification")}, 0
    except (ValueError, OSError, RuntimeError, ImportError, KeyError, TypeError) as exc:
        result, code = {"status":"stopped", "detail":str(exc)}, 2
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return code


if __name__ == "__main__":
    sys.exit(main())

