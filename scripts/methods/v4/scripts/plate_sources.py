"""Read well-labelled grid workbooks and explicit reference-file declarations."""

from pathlib import Path
import re

WELL_LABEL = re.compile(r"([A-Za-z]+[1-9]\d*)\s*[·•]\s*([^\s]+)\Z")
AMOUNT = re.compile(r"(.+?)\s+([\d.]+)\s*(mg|μL|µL|uL|eq)\Z")


def well_conditions(lines, temperature, default_no_additive, where):
    conditions = {"溶剂": lines[0].strip()}
    if temperature is not None:
        conditions["温度 (°C)"] = temperature
    for line in lines[1:]:
        time = re.fullmatch(r"([\d.]+)\s*h", line, re.I)
        if time:
            if "时间 (h)" in conditions:
                raise ValueError(f"Multiple reaction durations in {where}; verify the time for this well.")
            conditions["时间 (h)"] = float(time[1])
            continue
        additive = line.startswith("+")
        amount = AMOUNT.fullmatch(line.lstrip("+").strip())
        if not amount:
            raise ValueError(f"Unrecognized plate condition in {where}: {line}")
        name, quantity, unit = amount.groups()
        unit = "μL" if unit in ("uL", "µL") else unit
        if additive:
            if "添加剂" in conditions:
                raise ValueError(f"Multiple additives in {where}; supply each reagent and quantity in a manifest.")
            conditions["添加剂"] = name
        field = f"添加量 ({unit})" if additive else f"{name} ({unit})"
        if field in conditions:
            raise ValueError(f"Duplicate condition {field} in {where}")
        conditions[field] = float(quantity)
    if default_no_additive:
        conditions.setdefault("添加剂", "无")
    return conditions


def grid_mapping(path, acquisitions):
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter

    book = load_workbook(path, read_only=True, data_only=True)
    records = []
    notes = []
    try:
        for sheet in book:
            cells = list(sheet.values)
            headings = [r[0].strip() for r in cells if r and isinstance(r[0], str)
                        and all(v is None for v in r[1:])]
            if not headings or not any("表列溶剂" in h for h in headings):
                continue
            title = headings[0].split("|")
            plate = title[0].strip() if len(title) > 1 else sheet.title
            temp = re.search(r"([-+]?\d+(?:\.\d+)?)\s*(?:℃|°C)", headings[0])
            temperature = float(temp[1]) if temp else None
            no_additive = any("常规孔不加添加剂" in h for h in headings)
            for r, row in enumerate(cells):
                for c, cell in enumerate(row):
                    if not isinstance(cell, str) or not cell.strip():
                        continue
                    label, *lines = [line.strip() for line in cell.splitlines() if line.strip()]
                    match = WELL_LABEL.fullmatch(label)
                    if not match:
                        continue
                    well, sample = match.groups()
                    place = f"{sheet.title}!{get_column_letter(c + 1)}{r + 1}"
                    if not lines:
                        raise ValueError(f"Missing conditions for {sample} at {place}; verify the plate record.")
                    candidates = [k for k in acquisitions if Path(k).name == sample.casefold()
                                  or Path(k).name.endswith(("-" + sample.casefold(), "_" + sample.casefold()))]
                    if len(candidates) != 1:
                        raise ValueError(f"Expected one acquisition for {sample} at {place}; found {len(candidates)}")
                    filename = acquisitions[candidates[0]]["data_file"]
                    records.append({"sample_id": sample, "data_file": filename, "well": well.upper(),
                                    "role": "reaction", "source_sheet": sheet.title, "source_row": r + 1,
                                    "source_plate_cell": place, "plate_id": plate,
                                    "conditions": well_conditions(lines, temperature, no_additive, place)})
            notes.extend(headings)
    finally:
        book.close()
    return (records, notes) if records else None


def explicit_standards(package, acquisitions, mapped, root):
    # Only explicit file-to-role declarations are used; historic integrations are not inputs.
    files = list(package.glob("*原始交流与复核说明.md"))
    pattern = re.compile(r"`([^`/\\]+\.raw)`\s*为\s*([^，。；|\n]{0,28}(?:纯品|标准品))(?=[。；，|\s])", re.I)
    declarations = {}
    for path in files:
        if not path.resolve().is_relative_to(root):
            continue
        for n, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
            for filename, label in pattern.findall(line):
                key = Path(filename).stem.casefold()
                if key in declarations and label != declarations[key]["sample_type"]:
                    raise ValueError(f"Conflicting standard identities for {filename}")
                declarations[key] = {"role": "standard", "sample_type": label,
                                     "role_source": f"{path.relative_to(root).as_posix()}:{n}"}
    prefixes = {Path(r["data_file"]).stem[:-len(r["sample_id"])] for r in mapped}
    for key, declaration in sorted(declarations.items()):
        matches = [row["data_file"] for name, row in acquisitions.items() if Path(name).name == key]
        if len(matches) != 1:
            raise ValueError(f"Expected one acquisition for declared standard {key}; found {len(matches)}")
        filename, = matches
        stem = Path(filename).stem
        prefix = next(iter(prefixes)) if len(prefixes) == 1 else ""
        sample = stem[len(prefix):] if stem.startswith(prefix) else stem
        mapped.append({"data_file": filename, "sample_id": sample, **declaration})
