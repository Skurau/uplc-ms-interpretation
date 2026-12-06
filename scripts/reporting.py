"""Build three mutually consistent deliverables from a frozen scientific record."""
import json
import re
import unicodedata
from pathlib import Path
from tempfile import TemporaryDirectory

import reportlab
from pypdf import PdfReader

from canonical import digest
from report_pdf import verify_pdf, write_pdf
from report_text import FONTS, RECEIPT, TASKS, language, localized
from report_workbook import indexed_tables, write_and_verify


SECTIONS = {"conclusions": ("本批结论", "Batch conclusions"), "scope": ("分析范围", "Scope"),
            "evidence": ("关键证据", "Key evidence"), "pending": ("待定事项", "Open questions")}
TEMPLATE = "2.0.1-layout.2"


def render_trial(file, sheet, science):
    """Render only the representative observations supplied by draft trial extraction."""
    path=Path(file)
    lang=language(sheet)
    if sheet.get("status")!="draft":
        raise ValueError("representative trial requires a draft sheet")
    if path.exists() and PdfReader(str(path)).metadata.get("/Subject")!="uplc-ms/representative-trial-v1":
        raise FileExistsError(f"existing file is not a representative trial: {path}")
    tasks={t["task_id"]:t for t in sheet.get("tasks",[])}
    impact={
        "known_target":("目标和内标的通道、归属与积分边界决定本针响应比。","Target and standard channels, assignment and integration bounds determine the response ratio."),
        "candidate_comparison":("极性、配对窗口与空白判据决定主候选和背景合格子集。","Polarity, pairing windows and blank criteria determine qualifying candidates and their background-screened subset."),
        "feature_tracking":("通道、校正时间窗与背景影响峰组成员和条件比较。","Channels, aligned time windows and background affect feature membership and comparisons."),
        "structure_hypothesis":("候选清单、先例与分离证据影响假说评价和排序。","The approved candidates, precedents and isolation evidence affect evaluation and ranking."),
    }
    evidence=[]
    for item in science["evidence"]:
        task=item["task_id"]
        row=tasks.get(task,{})
        method=row.get("method") or row.get("scope",{}).get("method") or {}
        original=item.get("details") or {}
        details=dict(original) if isinstance(original,dict) else {"observations":original}
        info={localized(lang,"选项影响","Decision impact"):localized(lang,*impact[task])}
        if method:
            info[localized(lang,"试算方法","Trial method")]=method
        info.update(details)
        evidence.append({**item,"details":info})
    path.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=path.parent,prefix=".trial-render-") as work:
        candidate=Path(work)/"trial.pdf"
        plan=write_pdf(candidate,evidence,sheet["skill_release"]["release_id"],None,lang)
        verify_pdf(candidate,plan,None)
        candidate.replace(path)
    return {"physical_pages":len(plan),"representative_injections":sorted({e["injection_id"] for e in evidence})}


def formal_markdown(science, lang, task_ids, refs, pages, sheet):
    rows = science["conclusions"]
    known = {x["task_id"]: x for x in sheet["tasks"]}
    sections = []
    for section, names in SECTIONS.items():
        sections.append("## " + localized(lang,*names))
        for task in task_ids:
            if len(task_ids) > 1:
                sections.append("### " + localized(lang,*TASKS[task]))
            if section=="scope" and task in known and known[task].get("research_question"):
                sections.append(localized(lang,"研究问题　","Research question  ") + str(known[task]["research_question"]))
            matches=[row for row in rows if row["section"]==section and row["task_id"]==task]
            for row in matches:
                text=row[lang]
                if not isinstance(text,str) or not text.strip():
                    raise ValueError(f"missing localized conclusion for {task} / {section}")
                ids=row.get("evidence_ids", [])
                pmap=sorted({p for eid in ids for p in pages[eid]})
                xrefs=list(dict.fromkeys(a for eid in ids for a in refs.get(eid,[])))
                if pmap:
                    text+="  PDF " + ", ".join(f"[{p}](evidence.pdf#page={p})" for p in pmap)
                if xrefs:
                    text+="  Excel " + ", ".join(xrefs)
                sections.append(text)
            if not matches:
                if section=="pending":
                    sections.append(localized(lang,"无。","None."))
                elif section=="evidence":
                    ids=[e["evidence_id"] for e in science["evidence"] if e["task_id"]==task]
                    for eid in ids:
                        sections.append(f"{eid}  [PDF {pages[eid][0]}](evidence.pdf#page={pages[eid][0]})  Excel " + ", ".join(refs.get(eid,[])))
                elif section=="scope":
                    group=[e for e in science["evidence"] if e["task_id"]==task]
                    count=len({e.get("injection_id") for e in group if e.get("injection_id")})
                    methods=", ".join(f"{m.get('method_id')} {m.get('method_version')}" for m in sheet.get("method_refs",[]) if m.get("scope",{}).get("task_id",task)==task)
                    sections.append(localized(lang,f"证据覆盖 {count} 针。方法 {methods or '见决定锁'}。",f"Evidence covers {count} injections. Method {methods or 'see decision lock'}."))
                else:
                    raise ValueError(f"no structured batch conclusion for {task}")
    return unicodedata.normalize("NFC","\n\n".join(sections).replace("\r\n","\n").replace("\r","\n")+"\n")


def render_reports(output_dir, task_sheet, science, digests, dictionary):
    out=Path(output_dir)
    out.mkdir(parents=True,exist_ok=True)
    folder=out/"reproduce"/"results"
    targets=[out/"evidence.pdf",out/"results.xlsx",out/"summary.md",folder/"layout.json",folder/"evidence-pages.json"]
    if any(path.exists() for path in targets):
        raise FileExistsError("existing report revision: select a fresh output directory")
    lang=language(task_sheet)
    version=task_sheet["skill_release"]["release_id"]
    for key in ("release_sha256","science_sha256","input_sha256"):
        if not re.fullmatch("[a-f0-9]{64}",digests[key]):
            raise ValueError(f"invalid SHA-256: {key}")
    preliminary=[digests["input_sha256"][:12],digests["release_sha256"][:12],"000000000000"]
    task_ids=[k for k in TASKS if k in science.get("task_ids",[v["task_id"] for v in task_sheet["tasks"]])]
    evidence=science["evidence"]
    order={k:i for i,k in enumerate(TASKS)}
    positions={row.get("stable_injection_id",row["injection_id"]):i
               for i,row in enumerate(task_sheet.get("injections",[]))}
    role_order={"tracking_full":0,"tracking_comparison":1}
    evidence=sorted(evidence,key=lambda item:(order[item["task_id"]],positions.get(item["injection_id"],len(positions)),
                    item["injection_id"],role_order.get(item.get("panel_role"),0),item.get("subjects",[]),item["evidence_id"]))
    if len({e["evidence_id"] for e in evidence})!=len(evidence):
        raise ValueError("duplicate scientific evidence ID")
    with TemporaryDirectory(dir=out,prefix=".render-") as name:
        temp=Path(name)
        pdf=temp/"evidence.pdf"
        xlsx=temp/"results.xlsx"
        md=temp/"summary.md"
        plan=write_pdf(pdf,evidence,version,preliminary,lang)
        pages,_=verify_pdf(pdf,plan,preliminary)
        tables=indexed_tables(science,dictionary,pages,task_sheet,lang)
        row_index,refs=write_and_verify(xlsx,tables,dictionary,version,preliminary,lang)
        formal=formal_markdown(science,lang,task_ids,refs,pages,task_sheet)
        layout={"template":TEMPLATE,"language":lang,"renderer":{"reportlab":reportlab.Version,
                "fonts":{k:v[1] for k,v in FONTS.items()}},"paper_points":[1683.78,1190.55],
                "tables":row_index,"ordered_conclusion_keys":[[r["task_id"],r["section"],r.get("kind"),r.get("evidence_ids",[])] for r in science["conclusions"]],
                "formal_markdown":formal,"evidence_pages":plan}
        layout_sha=digest("layout",layout)
        result_sha=digest("result",{"science_sha256":digests["science_sha256"],"layout_sha256":layout_sha})
        codes=[*preliminary[:2],result_sha[:12]]
        final_plan=write_pdf(pdf,evidence,version,codes,lang)
        final_pages,fonts=verify_pdf(pdf,final_plan,codes)
        if final_plan!=plan or final_pages!=pages:
            raise ValueError("physical evidence mapping changed after fingerprint insertion")
        final_index,_=write_and_verify(xlsx,tables,dictionary,version,codes,lang)
        if final_index!=row_index:
            raise ValueError("workbook row or page map changed")
        header=f"# UPLC-MS {version}\n\nINPUT {codes[0]} · RELEASE {codes[1]} · RESULT {codes[2]}\n\n[{RECEIPT}]({RECEIPT})\n\n"
        md.write_bytes((header+formal).encode("utf-8"))
        reread=md.read_bytes().decode("utf-8").split("\n\n",3)
        if reread[1]!=f"INPUT {codes[0]} · RELEASE {codes[1]} · RESULT {codes[2]}" or reread[3]!=formal:
            raise ValueError("Markdown fingerprint or formal sections differ")
        for filename,value in (("layout.json",layout),("evidence-pages.json",plan)):
            (temp/filename).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        folder.mkdir(parents=True,exist_ok=True)
        for path in targets:
            (temp/path.name).replace(path)
    return {"layout_sha256":layout_sha,"result_sha256":result_sha,"layout":layout,
            "evidence_pages":pages,"self_check":{"checked_files":["results.xlsx","evidence.pdf","summary.md"],
            "physical_pages":len(plan),"embedded_font_subsets":fonts,"short_codes":codes}}
