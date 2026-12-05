"""Fixed evidence pages. Read scientific observations; never fit peaks during drawing."""
import io
import math
from functools import lru_cache
from itertools import zip_longest

from pypdf import PdfReader
from reportlab.lib import colors
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfgen.canvas import Canvas

from canonical import jcs
from report_text import RECEIPT, TASKS, face, font_profile, localized, printable, runs


PAGE = (1683.78, 1190.55)  # v3.4.1 A2 landscape points
W, H = PAGE
M, GAP = 34, 18
TEAL, RULE = "#17646F", "#AABBC0"
STATES = {
    "not_acquired": ("未采集", "Not acquired"),
    "not_detected": ("有效覆盖内未检出", "Not detected within coverage"),
    "extraction_failed": ("读取失败", "Extraction failed"),
    "not_available": ("缺少相应谱图", "Spectrum unavailable"),
    "not_applicable": ("不适用", "Not applicable"),
}
UV = ("uv_full","target_uv_local","target_uv_spectrum","is_uv_local","is_uv_spectrum")


def label(c, x, y, text, size=12, color="#24343C"):
    c.setFillColor(colors.HexColor(color))
    for font, part in runs(text):
        c.setFont(font, size)
        c.drawString(x, y, part)
        x += stringWidth(part,font,size)


@lru_cache(maxsize=8192)
def char_width(char, size):
    return stringWidth(char, face(char), size)


def wrap(text, width, size):
    lines = []
    for paragraph in str(text).replace("\t"," ").splitlines() or [""]:
        line, occupied = "", 0
        for char in paragraph:
            span = char_width(char,size)
            if line and occupied + span > width:
                lines.append(line)
                line, occupied = "", 0
            line += char
            occupied += span
        lines.append(line)
    return lines


def rect(c, box):
    c.setStrokeColor(colors.HexColor(RULE))
    c.setLineWidth(0.7)
    c.roundRect(*box, 5, stroke=1, fill=0)


def extent(values):
    return (min(values), max(values)) if values else None


def valid_series(panel):
    xx, yy = panel.get("x", []), panel.get("y", [])
    if len(xx) != len(yy):
        raise ValueError(f"unequal evidence axes: {panel.get('channel_id')}")
    return [(x,y) if x is not None and y is not None and math.isfinite(x) and math.isfinite(y) else None for x,y in zip(xx,yy)]


def panel_range(p):
    pts = [pt for pt in valid_series(p) if pt]
    return extent([pt[0] for pt in pts]), extent([pt[1] for pt in pts])


def structure(c, box, smiles):
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    from pathlib import Path
    import os

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid approved structure SMILES: {smiles}")
    draw = rdMolDraw2D.MolDraw2DCairo(720, 380)
    draw.drawOptions().fontFile = str(Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts" / "times.ttf")
    draw.DrawMolecule(mol)
    draw.FinishDrawing()
    c.drawImage(ImageReader(io.BytesIO(draw.GetDrawingText())), *box, preserveAspectRatio=True, anchor="c")


def chart(c, box, panel, lang):
    x,y,w,h = box
    rect(c, box)
    title = panel.get("label") or panel.get("channel_id") or panel["role"]
    title_lines = wrap(title,w-22,12)
    if len(title_lines) > 3:
        title_lines = title_lines[:2] + [localized(lang,"完整通道见本页明细","Full channel in evidence details")]
    for i, line in enumerate(title_lines):
        label(c,x+11,y+h-16-14*i,line,12,TEAL)
    if panel.get("indistinguishable"):
        label(c,x+11,y+h-16-14*len(title_lines),localized(lang,"当前证据无法区分","Current evidence cannot distinguish these candidates"),11,"#854814")
    if panel.get("smiles"):
        info=panel.get("candidate_info") or {}
        if info:
            structure(c,(x+12,y+18,w*.48,h-66),panel["smiles"])
            narrative=[]
            for key,names in (("support",("支持证据","Supporting evidence")),
                              ("conflicts",("冲突证据","Conflicting evidence")),
                              ("discriminator",("区分手段","Discriminating test"))):
                if info.get(key):
                    narrative.extend(wrap(localized(lang,*names)+"  "+printable(info[key]),w*.46,11))
            for i,line in enumerate(narrative[:18]):
                label(c,x+w*.51,y+h-48-i*15,line,11)
            if len(narrative)>18:
                label(c,x+w*.51,y+15,localized(lang,"完整证据见本条明细页","See evidence details for the full text"),11)
        else:
            structure(c,(x+12,y+12,w-24,h-52),panel["smiles"])
        return
    samples = valid_series(panel)
    points = [p for p in samples if p]
    if not points:
        state = panel.get("status") or "not_available"
        text = localized(lang,*STATES[state]) if state in STATES else state
        label(c,x+14,y+h/2,text,12)
        return
    xa, xb = panel.get("x_range") or panel.get("x_limits") or extent([p[0] for p in points])
    within = [p[1] for p in points if xa <= p[0] <= xb]
    if not within:
        label(c,x+14,y+h/2,localized(lang,"显示窗内无有效采样","No valid samples in display window"),12)
        return
    ya, yb = panel.get("y_range") or extent(within)
    if ya >= 0:
        ya=0
    if xa==xb:
        xa,xb=xa-0.5,xb+0.5
    if ya==yb:
        yb=ya+1
    yb+=0.12*(yb-ya)
    px,py,pw,ph=x+53,y+38,w-71,h-76-14*(len(title_lines)-1)
    X=lambda a:px+(a-xa)*pw/(xb-xa)
    Y=lambda a:py+(a-ya)*ph/(yb-ya)
    c.setLineWidth(0.6)
    c.setStrokeColor(colors.HexColor("#53646B"))
    c.line(px,py,px+pw,py)
    c.line(px,py,px,py+ph)
    for f in (0,0.5,1):
        xx,yy = px+f*pw,py+f*ph
        c.line(xx,py,xx,py-3)
        c.line(px-3,yy,px,yy)
        label(c,xx-12,py-12,f"{xa+f*(xb-xa):.4g}",9)
        label(c,x+5,yy-2,f"{ya+f*(yb-ya):.3g}",9)
    label(c,px+pw*.35,y+10,panel.get("x_label") or ("RT (min)" if panel.get("x_unit","min")=="min" else str(panel.get("x_unit"))),10)
    label(c,px+5,py+ph-2,panel.get("y_unit") or panel.get("unit") or "",9)
    path = c.beginPath()
    drawing = False
    for sample in samples:
        if sample is None or not xa<=sample[0]<=xb:
            drawing=False
            continue
        ax,ay = X(sample[0]),Y(sample[1])
        if drawing:
            path.lineTo(ax,ay)
        else:
            path.moveTo(ax,ay)
        drawing=True
    c.setStrokeColor(colors.HexColor(TEAL))
    c.setLineWidth(.9)
    c.drawPath(path)
    for i,peak in enumerate(panel.get("peaks", [])):
        apex=peak.get("rt_min",peak.get("x"))
        if apex is None or not xa<=apex<=xb:
            continue
        point=min(points,key=lambda p:abs(p[0]-apex))
        mx,my=X(point[0]),Y(point[1])
        c.setStrokeColor(colors.HexColor("#BD6385"))
        c.circle(mx,my,2.7,fill=0,stroke=1)
        bounds = [peak.get(k) for k in ("left_rt_min","right_rt_min")]
        baselines = [peak.get(k) for k in ("left_baseline","right_baseline")]
        for limit,base in zip(bounds,baselines):
            if limit is not None and xa<=limit<=xb:
                orig = min(points,key=lambda p:abs(p[0]-limit))
                c.setDash(2,2)
                c.line(X(limit),Y(base) if base is not None else py,X(limit),Y(orig[1]))
                c.setDash()
        if all(v is not None for v in [*baselines,*bounds]):
            c.line(X(bounds[0]),Y(baselines[0]),X(bounds[1]),Y(baselines[1]))
        span=f"{apex:.4f}"
        if peak.get("area") is not None:
            area=peak["area"]
            span+="  Area "+(f"{area:.3g}" if 0<abs(area)<0.005 else f"{area:.2f}")
        # Numeric annotations go beside the trace; the full competing-peak list also appears in details.
        if i<4:
            yy = min(py+ph-11-i*9, max(py+4,my+7+(i%2)*9))
            label(c,min(px+pw-stringWidth(span,"Times New Roman",8)-2,max(px,mx+2)),yy,span,8)


def missing(role, lang):
    return {"role":role,"label":role.replace("_"," "), "status":"not_available"}


def known_layout(panels, lang):
    keyed = {}
    extras=[]
    for original in panels:
        p = dict(original)
        role=p.get("role","")
        trace=p.get("trace_definition") or {}
        det=str(trace.get("detector") or "").lower()
        pol=trace.get("polarity")
        if role in ("target","internal_standard") and det in ("uv","pda"):
            if "uv_full" not in keyed:
                keyed["uv_full"]={**p,"role":"uv_full","x_limits":None}
            elif p["label"] == keyed["uv_full"].get("label"):
                found={q.get("peak_id",q.get("rt_min")) for q in keyed["uv_full"]["peaks"]}
                keyed["uv_full"]["peaks"] = [*keyed["uv_full"]["peaks"],*(q for q in p["peaks"] if q.get("peak_id",q.get("rt_min")) not in found)]
            role="is_uv_local" if role=="internal_standard" else "target_uv_local"
        elif role=="target" and det in ("ms","ms_eic","eic") and pol in ("+","positive","-","negative"):
            role="target_pos_eic" if pol in ("+","positive") else "target_neg_eic"
        elif role=="internal_standard" and det in ("ms","ms_eic","eic"):
            # v3.4.1 reserves the MS section for product/substrates; IS-EIC remains in the rerun record.
            continue
        p["role"]=role
        if role in keyed:
            extras.append(p)
        else:
            keyed[role]=p
    cols=(W-2*M-3*GAP)/4
    group=(W-2*M-2*GAP)/3
    slots=[((W/2-450,758,900,200),keyed.pop("uv_full",missing("uv_full",lang)))]
    for j,role in enumerate(UV[1:]):
        slots.append(((M+j*(cols+GAP),510,cols,230),keyed.pop(role,missing(role,lang))))
    for j,analyte in enumerate(("target","sub_1","sub_2")):
        prefix=analyte+"_"
        if not any(k.startswith(prefix) and ("_pos_" in k or "_neg_" in k) for k in keyed):
            continue
        for r,pol in enumerate(("pos","neg")):
            for k,kind in enumerate(("eic","spectrum")):
                role=f"{analyte}_{pol}_{kind}"
                ww=(group-12)/2
                slots.append(((M+j*(group+GAP)+k*(ww+12),292-218*r,ww,200),keyed.pop(role,missing(role,lang))))
    return [slots,*generic_pages([*keyed.values(),*extras])]


def generic_pages(panels):
    pages=[]
    for start in range(0,len(panels),4):
        slots=[]
        for j,p in enumerate(panels[start:start+4]):
            slots.append(((M+(j%2)*(W/2-24),595-(j//2)*415,W/2-56,390),p))
        pages.append(slots)
    return pages


def unresolved_candidates(entry):
    def evidence_set(values):
        return tuple(sorted(jcs(x) for x in (values if isinstance(values,list) else [values])))
    clusters={}
    for candidate in (entry.get("details") or {}).get("candidates",[]):
        observed=sorted({jcs({k:m.get(k) for k in ("peak_id","measured_mz")})
                         for m in candidate.get("measured_ion_matches",[])})
        key=(tuple(observed),evidence_set(candidate.get("support",[])),evidence_set(candidate.get("conflicts",[])))
        clusters.setdefault(key,[]).append(str(candidate["candidate_id"]))
    return sorted(sorted(ids) for ids in clusters.values() if len(ids)>1)


def page_plans(entry,lang):
    task=entry["task_id"]
    panels=[dict(p) for p in entry.get("panels",[])]
    if task=="known_target":
        return known_layout(panels,lang)
    if task=="candidate_comparison":
        pos,neg,other=[],[],[]
        for p in panels:
            pol=p.get("polarity") or p.get("role")
            if pol in ("positive","pos","+","pos_eic"):
                pos.append(p)
            elif pol in ("negative","neg","-","neg_eic"):
                neg.append(p)
            else:
                other.append(p)
        result=[]
        for a,b in zip_longest(pos,neg):
            a=a or missing("positive",lang)
            b=b or missing("negative",lang)
            bounds=[v for p in (a,b) for v in (panel_range(p)[0] or ())]
            if bounds:
                a["x_range"]=b["x_range"]=extent(bounds)
            result.append([((100,583,W-200,350),a),((100,188,W-200,350),b)])
        return result+generic_pages(other) or [[]]
    if task=="feature_tracking":
        pair=[p for p in panels if p.get("role") in ("comparison_a","comparison_b","local_a","local_b")]
        if len(pair)==2:
            bounds=[v for p in pair for v in (p.get("x_range") or p.get("x_limits") or panel_range(p)[0] or ())]
            if bounds:
                for p in pair:
                    p["x_range"]=extent(bounds)
            details=entry.get("details") or {}
            comparable=(entry.get("comparable") or details.get("fold_b_over_a") is not None or
                        details.get("status") in ("detected_a_only","detected_b_only","disappearance_supported","appearance_supported","neither_detected"))
            if bounds and comparable and pair[0].get("y_unit") and pair[0]["y_unit"] == pair[1].get("y_unit"):
                bounds=[pt[1] for p in pair for pt in valid_series(p) if pt and p["x_range"][0]<=pt[0]<=p["x_range"][1]]
                if bounds:
                    for p in pair:
                        p["y_range"]=extent(bounds)
            return generic_pages([p for p in panels if p not in pair])+generic_pages(pair)
    if task=="structure_hypothesis":
        measured=[p for p in panels if p.get("role")!="structure" and not p.get("smiles")]
        candidates=[p for p in panels if p.get("role")=="structure" or p.get("smiles")]
        candidate_info={c.get("candidate_id"):c for c in (entry.get("details") or {}).get("candidates",[])}
        ambiguous={k for group in unresolved_candidates(entry) for k in group}
        top=[]
        for i,p in enumerate(measured[:4]):
            width=(W-2*M-(max(len(measured[:4]),1)-1)*GAP)/max(len(measured[:4]),1)
            top.append(((M+i*(width+GAP),595,width,385),p))
        pages=[]
        for start in range(0,max(len(candidates),1),2):
            slots=list(top)
            for j,p in enumerate(candidates[start:start+2]):
                p["candidate_info"]=candidate_info.get(p.get("label"),{})
                p["indistinguishable"]=str(p.get("label")) in ambiguous
                slots.append(((M+j*(W/2-24),190,W/2-56,370),p))
            pages.append(slots)
        return pages+generic_pages(measured[4:])
    return generic_pages(panels) or [[]]


def descriptions(entry, lang):
    lines=[]
    if entry["task_id"]=="structure_hypothesis":
        for group in unresolved_candidates(entry):
            lines.extend(wrap(localized(lang,"当前证据无法区分","Current evidence cannot distinguish these candidates")+"  "+", ".join(group),W-2*M,11))
    for k in ("injection_label","target_id","group_id","status","reason","details"):
        v=entry.get(k)
        if v is not None and v!="":
            if isinstance(v,dict) and lang in v:
                v=v[lang]
            if k=="details" and isinstance(v,dict):
                for field,value in v.items():
                    if value is not None and value != []:
                        lines.extend(wrap(f"{field}  {printable(value)}",W-2*M,11))
            else:
                lines.extend(wrap(f"{k}  {printable(v)}",W-2*M,11))
    for p in entry.get("panels",[]):
        lines.extend(wrap(f"{p.get('role','')}  {p.get('label') or p.get('channel_id','')}",W-2*M,11))
        for peak in p.get("peaks",[]):
            fields=[]
            for key in ("rt_min","left_rt_min","right_rt_min","area","left_baseline","right_baseline"):
                if peak.get(key) is not None:
                    fields.append(f"{key}={peak[key]:.8g}")
            if fields:
                lines.extend(wrap("  ".join(fields),W-2*M,11))
    return lines


def write_pdf(path, evidence, version, codes, lang):
    font_profile()
    c=Canvas(str(path),pagesize=PAGE,pageCompression=1,invariant=1)
    if codes is None:
        c.setSubject("uplc-ms/representative-trial-v1")
    if not evidence:
        raise ValueError("no injection evidence pages")
    expected=[]
    for e in evidence:
        eid=e["evidence_id"]
        if not eid or any(ch.isspace() for ch in eid):
            raise ValueError("invalid evidence identifier")
        plots=page_plans(e,lang)
        details=descriptions(e,lang)
        known=e["task_id"]=="known_target"
        capacity=5 if known else 8
        overflow=details[capacity:]
        detail_pages=[overflow[i:i+62] for i in range(0,len(overflow),62)]
        total=len(plots)+len(detail_pages)
        for n in range(total):
            physical=len(expected)+1
            expected.append({"evidence_id":eid,"page":physical,"continuation":n+1,
                             "slots":[p.get("role") for _,p in plots[n]] if n<len(plots) else []})
            if codes is None:
                label(c,M,H-22,localized(lang,"DRAFT   代表样品试算｜待确认","DRAFT   Representative injections | Method review"),14,"#854814")
            elif physical==1:
                label(c,M,H-22,f"UPLC-MS {version}     INPUT {codes[0]}     RELEASE {codes[1]}     RESULT {codes[2]}     {RECEIPT}",11)
            c.bookmarkPage(f"e{physical}")
            if n==0:
                c.addOutlineEntry(f"{e.get('injection_label') or e.get('title') or e.get('injection_id','')} / {e['task_id']} / {physical}",f"e{physical}",level=0)
            label(c,M,H-60,localized(lang,*TASKS[e["task_id"]]),22,TEAL)
            label(c,M,H-87,f"EVIDENCE {eid}    {n+1}/{total}",12)
            label(c,M,H-111,f"{e.get('injection_label') or e.get('title') or ''}    {e.get('injection_id','')}",13)
            if n < len(plots):
                for box,p in plots[n]:
                    chart(c,box,p,lang)
                text=details[:capacity] if n==0 else []
                top=H-139 if known else 157
            else:
                text=detail_pages[n-len(plots)]
                top=H-145
            for j,line in enumerate(text):
                label(c,M,top-j*15,line,11)
            label(c,W/2,23,str(physical),10)
            c.showPage()
    c.save()
    return expected


def verify_pdf(path, plan, codes):
    pdf=PdfReader(str(path),strict=True)
    if len(pdf.pages)!=len(plan):
        raise ValueError("physical page count differs")
    mapped={}
    font_names=set()
    for page,record in zip(pdf.pages,plan):
        def inspect(text,cm,tm,font,size):
            if not text.strip():
                return
            descriptor=font.get("/FontDescriptor") if font else None
            if descriptor is None or "/FontFile2" not in descriptor.get_object():
                raise ValueError(f"PDF page {record['page']}: non-embedded typeface")
            font_names.add(str(font.get("/BaseFont")))
        text=page.extract_text(visitor_text=inspect)
        if f"EVIDENCE {record['evidence_id']}    {record['continuation']}/" not in text:
            raise ValueError(f"physical evidence anchor missing on page {record['page']}")
        if codes is None:
            if "DRAFT" not in text or RECEIPT in text:
                raise ValueError("draft page lacks a draft marker or contains a formal receipt link")
        elif record["page"]==1:
            fingerprint=f"INPUT {codes[0]}     RELEASE {codes[1]}     RESULT {codes[2]}"
            if fingerprint not in text or RECEIPT not in text:
                raise ValueError("PDF fingerprint box differs")
        mapped.setdefault(record["evidence_id"],[]).append(record["page"])
    return mapped,sorted(font_names)
