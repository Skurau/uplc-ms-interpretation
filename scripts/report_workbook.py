"""Render and independently read back the dictionary-defined scientific workbook."""
import math
from collections import defaultdict

from openpyxl import Workbook, load_workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from report_text import RECEIPT, enum_text, localized, printable, runs


def number_format(spec, value, row):
    tag = spec[5] if len(spec) > 5 else None
    if tag == "by_response_basis":
        tag = "ratio" if row.get("response_unit") == "1" else "area"
    digits = {"rt": 2, "area": 0, "ratio": 4, "fold": 1, "fraction": 1,
              "wavelength": 0, "theoretical_mz": 4, "observed_mz": 1, "integer": 0}.get(tag)
    if digits is None:
        return "General"
    if tag == "fold" and value not in (0.5, 2) and round(value, 1) in (0.5, 2):
        return "0.0##############"
    factor = 100 if tag == "fraction" else 1
    if value != 0 and abs(value * factor) < 0.5 * (10 ** -digits):
        return "0.00E+00%" if tag == "fraction" else "0.00E+00"
    return "0" + ("." + "0" * digits if digits else "") + ("%" if tag == "fraction" else "")


def rich_cell(cell, value, *, header=False, fmt=None, warn=False):
    color = "FFFFFF" if header else ("943C08" if warn else "202A31")
    parts = runs(value) if isinstance(value, str) else []
    name = parts[0][0] if parts else "Times New Roman"
    cell.font = Font(name=name, size=11, bold=header, color=color)
    cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    if len(parts) > 1:
        cell.value = CellRichText([TextBlock(InlineFont(rFont=n, sz=11, b=header, color=color), s)
                                   for n, s in parts])
    else:
        cell.value = value
        if isinstance(value, str):
            cell.data_type = "s"  # Protect specimen names or supplied notes beginning with "=".
    if header or warn:
        cell.fill = PatternFill("solid", fgColor="284D5B" if header else "FFD59C")
    if fmt:
        cell.number_format = fmt


def evidence_ids(row):
    return row.get("evidence_ids") or ([row["evidence_id"]] if row.get("evidence_id") else [])


def indexed_tables(science, dictionary, pages, sheet, lang):
    tables = {}
    known_tasks = science.get("task_ids", [x["task_id"] for x in sheet["tasks"]])
    requirements = {"known_target": ["known_target"], "candidate_comparison": ["substrate_summary", "target_injections"],
                    "feature_tracking": ["condition_trends", "peak_observations", "detection_matrix"],
                    "structure_hypothesis": ["isolation_priority", "structural_hypotheses"]}
    requested = {name for task in known_tasks for name in requirements[task]}
    data = science.get("tables", {})
    if data.get("condition_trends"):
        requested.add("condition_trends")
    cells = science.get("matrix_cells", [])
    dynamic = defaultdict(dict)
    order = []
    for cell in cells:
        key = tuple(cell.get(k) for k in dictionary["tables"]["detection_matrix"]["columns"])
        inj = cell["injection_id"]
        if inj in dynamic[key]:
            raise ValueError(f"duplicate detection matrix cell: {key}, {inj}")
        dynamic[key][inj] = cell
        if inj not in order:
            order.append(inj)
    explicit = science.get("injection_order")
    if explicit is None:
        explicit = [row.get("stable_injection_id",row["injection_id"]) for row in sheet.get("injections",[])
                    if row.get("selected",True)]
    if not explicit:
        explicit = [e["injection_id"] for e in science["evidence"] if e["task_id"] == "feature_tracking"]
    order = list(dict.fromkeys([*explicit, *order]))
    for name, table in dictionary["tables"].items():
        if name not in requested:
            continue
        cols = list(table["columns"])
        rows = [dict(row) for row in data.get(name, [])]
        if name == "detection_matrix":
            if not rows:
                rows = [dict(zip(cols, key)) for key in dynamic]
            for row in rows:
                values = dynamic[tuple(row.get(k) for k in cols)]
                for inj in order:
                    if inj not in values:
                        raise ValueError(f"missing matrix coverage: {row.get('group_id')}, {inj}")
                    cell = values[inj]
                    value = cell.get("comparable_response")
                    row[inj] = value if value is not None else enum_text(dictionary, "matrix_status", cell["matrix_status"], lang)
            cols += order
        for row in rows:
            ids = evidence_ids(row)
            if "evidence_page" in cols and not ids:
                raise ValueError(f"missing evidence reference for {name}: {row.get('injection_id', row.get('hypothesis_id'))}")
            if ids:
                if any(key not in pages for key in ids):
                    raise ValueError(f"unknown evidence reference in {name}: {ids}")
                if "evidence_page" in cols:
                    row["evidence_page"] = min(page for key in ids for page in pages[key])
        tables[name] = (cols, rows)
    field_ids = list(dict.fromkeys(col for cols, _ in tables.values() for col in cols if col in dictionary["fields"]))
    if "detection_matrix" in tables:
        field_ids.extend(k for k in ("matrix_status", "comparable_response") if k not in field_ids)
    dictionary_rows = []
    for key in field_ids:
        zh, en, dtype, unit, null, fmt, enum = (dictionary["fields"][key] + [None] * 7)[:7]
        enum_map = dictionary["enums"].get(enum, {})
        dictionary_rows.append(dict(field_id=key, zh_name=zh, en_name=en, data_type=dtype, unit_definition=unit,
                                    null_rule=dictionary["conventions"]["nulls"].get(null, null) if lang=="zh" else null,
                                    display_format=fmt, allowed_values="\n".join(f"{v}: {pair[0]} / {pair[1]}" for v, pair in enum_map.items())))
    tables["dictionary"] = (dictionary["tables"]["dictionary"]["columns"], dictionary_rows)
    return tables


def write_and_verify(path, tables, dictionary, version, codes, lang):
    wb = Workbook()
    wb.remove(wb.active)
    expected = {}
    layout = []
    refs = defaultdict(list)
    for table_id, (cols, rows) in tables.items():
        name = dictionary["tables"][table_id][lang]
        ws = wb.create_sheet(name)
        if len(cols) > 16384 or len(rows) > 1048572:
            raise ValueError(f"Excel capacity exceeded: {table_id}")
        start = 3 if len(wb.worksheets) == 1 else 1
        if start == 3:
            for i, text in enumerate([f"UPLC-MS {version}", *codes, RECEIPT], 1):
                rich_cell(ws.cell(1, i), text)
        widths = []
        row_keys = []
        for col, key in enumerate(cols, 1):
            spec = dictionary["fields"].get(key)
            label = spec[lang == "en"] if spec else key
            if spec and spec[3] not in (None, "1", "page") and not spec[3].startswith("@"):
                label += " (" + spec[3] + ")"
            rich_cell(ws.cell(start, col), label, header=True)
            widths.append(min(65, max(17, len(label) * (1.6 if lang == "zh" else 1.1) + 2)))
            ws.column_dimensions[get_column_letter(col)].width = widths[-1]
        ws.row_dimensions[start].height = 44
        for i, row in enumerate(rows, start + 1):
            ids = evidence_ids(row)
            for eid in ids:
                refs[eid].append(f"{name}!{i}")
            record_key = [row.get(k) for k in ("injection_id","target_id","substrate_id","peak_id","group_id","hypothesis_id","condition_a","condition_b","trace","response_basis","response_unit","field_id") if row.get(k) is not None]
            row_keys.append({"key": record_key, "page": row.get("evidence_page"), "evidence_ids": ids})
            max_lines = 1
            for col, key in enumerate(cols, 1):
                value = enum_text(dictionary, key, row.get(key), lang)
                alias=row.get({"injection_id":"injection_label","sample_id":"sample_label"}.get(key,""))
                if alias and value and alias != value:
                    value=f"{alias}\n{value}"
                fmt = None
                if isinstance(value, (int, float)) and not isinstance(value, bool):
                    if not math.isfinite(value):
                        raise ValueError(f"non-finite report number: {table_id}.{key}")
                    spec = dictionary["fields"].get(key, dictionary["fields"]["comparable_response"])
                    fmt = number_format(spec, value, row)
                elif value is not None:
                    value = printable(value)
                    if len(value) > 32767:
                        raise ValueError(f"Excel cell capacity exceeded: {name}!{i}/{key}")
                    lines = sum(max(1, math.ceil(sum(2 if ord(c)>255 else 1 for c in line) / widths[col-1])) for line in value.split("\n"))
                    max_lines = max(max_lines, lines)
                cell = ws.cell(i, col)
                warn = row.get("quant_result") == "provisional" and key in ("response_ratio", "target_area", "quant_result")
                rich_cell(cell, value, fmt=fmt, warn=warn)
                if key == "evidence_page" and value:
                    cell.hyperlink = f"evidence.pdf#page={value}"
                expected[(name, cell.coordinate)] = value
            ws.row_dimensions[i].height = min(409, max(19, 14 * max_lines + 4))
        ws.freeze_panes = f"A{start+1}"
        ws.auto_filter.ref = f"A{start}:{get_column_letter(len(cols))}{max(start,ws.max_row)}"
        layout.append({"table_id": table_id, "columns": cols, "rows": row_keys})
    wb.save(path)
    reopened = load_workbook(path, rich_text=True)
    if [s.title for s in reopened] != [dictionary["tables"][k][lang] for k in tables]:
        raise ValueError("workbook table order differs")
    if [str(reopened.worksheets[0].cell(1, i).value) for i in range(2,5)] != list(codes):
        raise ValueError("workbook fingerprint mismatch")
    for (name, addr), value in expected.items():
        cell = reopened[name][addr]
        actual = cell.value
        if isinstance(value, (int, float)):
            # OOXML numeric cells round to Excel's 15–16 significant digits; raw precision is in results/.
            valid = cell.data_type == "n" and isinstance(actual,(int,float)) and math.isclose(actual, value, rel_tol=2e-15, abs_tol=0)
        else:
            valid = (actual is None if value in ("", None) else str(actual) == value)
        if not valid:
            raise ValueError(f"workbook value differs at {name}!{addr}: {actual!r} / {value!r}")
    for ws in reopened:
        for row in ws:
            for cell in row:
                value = cell.value
                if value is not None or (ws.title, cell.coordinate) in expected:
                    alignment = cell.alignment
                    if (alignment.horizontal, alignment.vertical, alignment.wrap_text) != ("center", "center", True):
                        raise ValueError(f"workbook alignment differs at {ws.title}!{cell.coordinate}")
                if isinstance(value, (str,CellRichText)) and value:
                    actual = ([(part.font.rFont, part.text) for part in value] if isinstance(value,CellRichText)
                              else [(cell.font.name,str(value))])
                    if actual != runs(str(value)):
                        raise ValueError(f"workbook font differs at {ws.title}!{cell.coordinate}")
    reopened.close()
    return layout, refs
