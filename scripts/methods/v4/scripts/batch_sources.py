"""Load a manifest, or discover a batch from one explicitly supplied input directory."""

import csv
import json
import math
from pathlib import Path, PureWindowsPath
import re
import stat

from plate_sources import explicit_standards, grid_mapping


TRACE_COLUMNS = {"channel_id", "detector", "rt_min", "intensity"}
MANIFEST_NAMES = {"batch", "manifest", "input_manifest", "sample_manifest", "tracking_manifest"}
FIELDS = {
    "样品编号": "sample_id", "样品id": "sample_id", "raw 文件名": "data_file",
    "raw文件名": "data_file", "数据文件": "data_file", "进样编号": "injection_id",
    "样品类型": "sample_type", "反应板": "plate_id", "反应孔位": "well",
    "仪器进样位": "bottle", "板位表原单元格": "source_plate_cell",
    "无添加剂参照": "no_additive_comparator", "反应编号": "reaction_id",
    "方法编号": "method_id", "角色": "role", "底物编号": "substrate_id",
    "板号": "plate_id", "孔位": "well", "进样id": "injection_id",
    "sample id": "sample_id", "injection id": "injection_id", "raw file": "data_file",
    "data file": "data_file", "sample type": "sample_type", "format": "format", "数据格式": "format",
}
FIELDS.update({key: key for key in (*FIELDS.values(), "reference_id")})
ROLES = {"主筛反应": "reaction", "参照反应": "reaction", "反应": "reaction",
         "空白": "blank", "底物空白": "substrate_blank", "试剂空白": "reagent_blank",
         "标准品": "standard", "质控": "qc"}
ROLE_NAMES = {"reaction", "blank", "substrate_blank", "reagent_blank", "standard", "qc"}
REPORT_NAME = re.compile(r"result|report|evidence|analysis|history|archive|output|replay|reproduc|"
                         r"selection|selected|decision_lock|preflight|paired_effects|saturation|"
                         r"source_hash|verification|验收|历史|归档|复算|结果|报告|交付", re.I)


def read_json(path):
    def unique_fields(pairs):
        record = {}
        for key, value in pairs:
            if key in record:
                raise ValueError(f"Duplicate JSON field {key!r} in {path}; verify the source values.")
            record[key] = value
        return record

    def invalid_constant(token):
        raise ValueError(f"Non-finite JSON value {token} in {path}; verify the measured or missing value.")

    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_fields,
                      parse_constant=invalid_constant)


def check_source(path, allowed):
    if not path.resolve().is_relative_to(allowed):
        raise ValueError(f"Input outside the supplied directory: {path}")


def check_raw_contents(path):
    # A vendor reader may follow links inside a declared acquisition.
    pending = [path] if path.is_dir() else []
    while pending:
        for member in pending.pop().iterdir():
            attrs = member.lstat()
            if stat.S_ISLNK(attrs.st_mode) or getattr(attrs, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                raise ValueError(f"Linked RAW component requires an independent input copy: {member}")
            if stat.S_ISDIR(attrs.st_mode):
                pending.append(member)


def checked_manifest(document, base, allowed=None):
    for sample in document["samples"]:
        if not isinstance(sample, dict):
            continue
        # The importer must check the same paths and methods that normalization will pass to analysis.
        declared_fields = {}
        for key, value in sample.items():
            field = FIELDS.get(key.strip().casefold(), key.strip())
            if field not in ("data_file", "path", "profile", "method_id", "format"):
                continue
            value = value.strip() if isinstance(value, str) else value
            if field in declared_fields and value != declared_fields[field]:
                raise ValueError(f"Conflicting {field} in sample {sample.get('injection_id', sample)}")
            declared_fields[field] = value
        methods = {}
        if str(declared_fields.get("method_id") or "").strip():
            methods["manifest"] = str(declared_fields["method_id"]).strip()
        metadata = {}
        for key in ("data_file", "path", "profile"):
            value = declared_fields.get(key)
            if isinstance(value, str) and value:
                path = base / value
                if allowed is not None:
                    check_source(path, allowed)
                    if path.suffix.lower() == ".raw":
                        check_raw_contents(path)
                    if key == "profile":
                        check_source(path.with_suffix(path.suffix + ".csv"), allowed)
                if key == "profile" or path in metadata or not path.exists():
                    continue
                suffix = path.suffix.lower()
                if suffix == ".raw" and path.is_dir():
                    row = {"format": "raw", "method_id": raw_method(path)}
                elif suffix == ".csv" and path.is_file():
                    row = csv_source(path)
                elif suffix == ".json" and path.is_file():
                    export = read_json(path)
                    row = dac_source(export) if isinstance(export, dict) else None
                else:
                    row = None
                metadata[path] = row or {}
                if metadata[path].get("method_id"):
                    methods[value] = metadata[path]["method_id"]
        if len(set(methods.values())) > 1:
            raise ValueError(f"Conflicting method IDs for {sample.get('injection_id', sample.get('data_file'))}: {methods}")
        if methods and not str(declared_fields.get("method_id") or "").strip():
            sample["method_id"] = next(iter(methods.values()))
        effective = declared_fields.get("path") or declared_fields.get("data_file")
        if isinstance(effective, str):
            row = metadata.get(base / effective, {})
            declared = declared_fields.get("format") or document.get("format")
            verify_format(declared, row.get("format"), effective)
            if row.get("format") and not declared:
                sample["format"] = row["format"]
            if not declared_fields.get("profile") and "functions" in row and "functions" not in sample and "functions" not in document:
                sample["functions"] = row["functions"]
    return document, base


def derived_equivalents(rows, notes):
    fixed_scale = any(re.search(r"均使用底物.{1,90}?\d+(?:\.\d+)?\s*mmol", note) for note in notes)
    if not fixed_scale:
        return set()
    reaction_rows = [row.get("conditions", {}) for row in rows if row.get("role") == "reaction"]
    if not reaction_rows:
        return set()
    derived = set()
    for key in reaction_rows[0]:
        mass = key[:-5] + " (mg)"
        if not key.endswith(" (eq)") or not all(key in r and mass in r for r in reaction_rows):
            continue
        pairs = {(r[mass], r[key]) for r in reaction_rows}
        if len(pairs) == len({m for m, _ in pairs}) == len({n for _, n in pairs}):
            derived.add(key)
    return derived


def sample_role(label):
    label = str(label).strip().casefold()
    if label in ROLE_NAMES:
        return label
    return "standard" if label.endswith("纯品") else ROLES.get(label, "unknown")


def mapping_table(values, path, sheet=None):
    rows = enumerate(values, 1)
    notes = []
    location = f"{path.name}, {sheet}" if sheet else path.name
    for row_no, values in rows:
        titles = [str(v).strip() if v is not None else "" for v in values]
        keys = [FIELDS.get(title.casefold()) for title in titles]
        if "sample_id" in keys and "data_file" in keys:
            break
        notes.extend(title for title in titles if title)
    else:
        return None
    headers = [key or title for key, title in zip(keys, titles) if title]
    if len(headers) != len(set(headers)):
        raise ValueError(f"Duplicate mapping columns in {location}:{row_no}")
    records = []
    for row_no, values in rows:
        if not any(v is not None and str(v).strip() for v in values):
            continue
        if any(v is not None and str(v).strip() for v in values[len(titles):]):
            raise ValueError(f"Data beyond mapping headers in {location}:{row_no}")
        row = {"source_row": row_no}
        if sheet:
            row["source_sheet"] = sheet
        conditions = {}
        for title, key, value in zip(titles, keys, values):
            if value is None or isinstance(value, str) and not value.strip():
                continue
            if not title:
                raise ValueError(f"Missing mapping column header in {location}:{row_no}")
            if key:
                row[key] = str(value).strip()
            else:
                conditions[title] = value.isoformat() if hasattr(value, "isoformat") else value
        if not row.get("sample_id") or not row.get("data_file"):
            raise ValueError(f"Incomplete sample/file mapping in {location}:{row_no}")
        if conditions:
            row["conditions"] = conditions
        if "role" in row or "sample_type" in row:
            role = sample_role(row.get("role", row.get("sample_type")))
            kind = sample_role(row.get("sample_type"))
            if "role" in row and kind != "unknown" and role != kind:
                raise ValueError(f"Conflicting role and sample type in {location}:{row_no}")
            row["role"] = role
        records.append(row)
    return records, notes


def worksheet_mapping(path):
    from openpyxl import load_workbook

    tables = []
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        for sheet in book:
            table = mapping_table(sheet.values, path, sheet.title)
            if table is not None:
                tables.append(table)
    finally:
        book.close()
    if len(tables) > 1:
        raise ValueError(f"Multiple sample mapping tables in {path.name}; supply an explicit manifest.")
    return tables[0] if tables else None


def raw_method(path):
    header = path / "_HEADER.TXT"
    if not header.is_file():
        return None
    labels = {}
    for line in header.read_bytes().decode("utf-8", errors="replace").splitlines():
        key, _, value = line.partition(":")
        key = key.removeprefix("$$").strip()
        if key in ("Inlet Method", "MS Method") and value.strip():
            labels[key] = PureWindowsPath(value.strip()).name
    return " | ".join(labels[k] for k in ("Inlet Method", "MS Method") if k in labels) or None


def verify_format(declared, detected, filename):
    if isinstance(declared, str) and detected:
        label = declared.strip().casefold()
        if label in ("raw", "waters_raw", "dac", "trace_csv") and ("raw" if label == "waters_raw" else label) != detected:
            raise ValueError(f"Conflicting input formats for {filename}: declared {declared}, detected {detected}")


def target_well_map(path, root, package):
    """Read a well map that explicitly names both the RAW and theoretical ions per row."""
    from openpyxl import load_workbook

    required = {"RAW 文件名", "RAW 相对路径", "底物编号", "底物 SMILES", "添加剂", "候选分子式",
                "理论 [M+H]⁺ m/z", "理论 [M−H]⁻ m/z", "内标"}
    book = load_workbook(path, read_only=True, data_only=True)
    result = None
    try:
        for sheet in book:
            rows = iter(sheet.values)
            headers = next(rows, ())
            if not required.issubset(headers):
                continue
            if result is not None or len([h for h in headers if h]) != len({h for h in headers if h}):
                raise ValueError(f"Ambiguous target well map in {path.name}")
            identity_fields = required - {"添加剂"} | {"W 孔号", "板号", "底物 CAS", "内标 SMILES", "试剂 SMILES",
                       "候选数", "采集瓶位（原记录）", "结构表位置", "产物推演说明（源表）"}
            factors = [h for h in headers if isinstance(h, str) and h not in identity_fields
                       and not re.fullmatch(r"候选\s*\d+\s*(?:SMILES|平均分子量（g/mol）)", h)]
            samples, reactions = [], {}
            for number, values in enumerate(rows, 2):
                row = dict(zip(headers, values))
                filename, relative = row["RAW 文件名"], row["RAW 相对路径"]
                if (not any(str(value).lower().endswith(".raw") for value in (filename, relative))
                        and all(row[field] is None for field in ("底物编号", "底物 SMILES", "候选分子式"))):
                    continue
                if not isinstance(relative, str) or not relative or PureWindowsPath(relative).anchor:
                    raise ValueError(f"Expected relative RAW path at {sheet.title}:{number}")
                raw = mapped_path(relative, root, package)
                if raw.name != filename or raw.suffix.lower() != ".raw":
                    raise ValueError(f"RAW name and path disagree at {sheet.title}:{number}")
                check_raw_contents(raw)
                substrate = str(row["底物编号"]) if row["底物编号"] is not None else ""
                if not substrate or not row["添加剂"]:
                    raise ValueError(f"Missing substrate or additive at {sheet.title}:{number}")
                masses = [row["理论 [M+H]⁺ m/z"], row["理论 [M−H]⁻ m/z"]]
                if not all(type(m) in (int, float) and math.isfinite(m) and 1 <= m <= 100000 for m in masses):
                    raise ValueError(f"Invalid theoretical m/z at {sheet.title}:{number}")
                product = {"formula": row["候选分子式"], "mz_positive": masses[0], "mz_negative": masses[1],
                           "candidates": [{"smiles": row[h]} for h in headers if isinstance(h, str)
                                          and re.fullmatch(r"候选\s*\d+\s*SMILES", h) and row[h]]}
                compounds = [{"smiles": row["底物 SMILES"]}]
                if row.get("试剂 SMILES"):
                    compounds.append({"role": "reagent", "smiles": row["试剂 SMILES"]})
                standard = {"status": "used", "name": row["内标"]}
                if row.get("内标 SMILES"):
                    standard["smiles"] = row["内标 SMILES"]
                reaction = {"product": product, "substrates": compounds, "internal_standard": standard}
                if reactions.setdefault(substrate, reaction) != reaction:
                    raise ValueError(f"Conflicting target or substrate for {substrate} at {sheet.title}:{number}")
                conditions = {h: row[h] for h in factors}
                if any(v is None for v in conditions.values()):
                    raise ValueError(f"Incomplete reaction conditions at {sheet.title}:{number}")
                sample = {"injection_id": raw.stem, "sample_id": raw.stem, "format": "waters_raw",
                          "data_file": raw.relative_to(root).as_posix(), "reaction_id": substrate, "role": "reaction",
                          "substrate_id": substrate, "conditions": conditions, "method_id": raw_method(raw),
                          "source_sheet": sheet.title, "source_row": number}
                if row.get("W 孔号"):
                    sample["well"] = row["W 孔号"]
                if row.get("板号"):
                    sample["plate_id"] = row["板号"]
                samples.append(sample)
            if not samples:
                raise ValueError(f"Empty target well map in {path.name}")
            ids = [s["injection_id"] for s in samples]
            if len(ids) != len(set(ids)):
                raise ValueError(f"Duplicate acquisition in {path.name}")
            targets = [{"reaction_id": key, "role": "candidate_product", "polarity": sign,
                        "theoretical_mz": reaction["product"][field],
                        "nominal_mz": math.floor(reaction["product"][field] + .5)}
                       for key, reaction in sorted(reactions.items())
                       for sign, field in (("+", "mz_positive"), ("-", "mz_negative"))]
            result = {"layout": "plate" if any(s.get("plate_id") or s.get("well") for s in samples) else "individual",
                      "reactions": reactions, "samples": samples, "targets": targets,
                      "source_workbook": path.name if path.parent == root else str(path)}
    finally:
        book.close()
    return result


def csv_source(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = set(reader.fieldnames or ())
        if not TRACE_COLUMNS <= fields:
            return None
        if len(reader.fieldnames) != len(fields):
            raise ValueError(f"Duplicate trace CSV columns in {path.name}; verify the channel and measurement columns.")
        row = {"format": "trace_csv"}
        if "method_id" in fields:
            methods = {(r.get("method_id") or "").strip() for r in reader}
            if len(methods) > 1:
                raise ValueError(f"Multiple or incomplete method IDs in {path.name}")
            if methods and "" not in methods:
                row["method_id"] = methods.pop()
        return row


def dac_source(document):
    functions = document.get("functions")
    curves = document.get("curves")
    if not isinstance(functions, list) or not isinstance(curves, list):
        return None
    specs = []
    for fn in functions:
        kind = str(fn["type"]).casefold()
        if kind in {"sir", "mrm"} and fn.get("chromatogram_channels"):
            from targeted_channels import targeted_spec
            specs.append(targeted_spec(fn))
            continue
        if kind not in {"diode array", "scan", "sir"}:
            continue
        coordinates = set()
        for curve in curves:
            if curve.get("function") != fn["function"]:
                continue
            try:
                coordinate = float(curve["channel"])
            except (TypeError, ValueError, KeyError):
                continue  # TIC and other named vendor traces have no mass or wavelength.
            if math.isfinite(coordinate):
                coordinates.add(coordinate)
        if not coordinates:
            continue
        detector = "UV" if kind == "diode array" else "MS"
        spec = {"function": fn["function"], "detector": detector}
        spec["wavelengths_nm" if detector == "UV" else "masses"] = sorted(coordinates)
        if detector == "MS":
            spec["polarity"] = fn.get("polarity") if fn.get("polarity") in ("+", "-") else "unknown"
        if fn.get("intensity_unit"):
            spec["intensity_unit"] = fn["intensity_unit"]
        specs.append(spec)
    row = {"format": "dac", "functions": specs}
    if isinstance(document.get("method_id"), str) and document["method_id"].strip():
        row["method_id"] = document["method_id"].strip()
    return row


def injection_name(path):
    name = path.stem
    return name[:-4] if path.suffix.lower() == ".json" and name.lower().endswith(".raw") else name


def mapped_path(filename, source, package):
    relative = PureWindowsPath(filename)
    if relative.anchor or ".." in relative.parts or not relative.name:
        raise ValueError(f"Mapping outside the input directory: {filename}; use an explicit manifest.")
    # A table beside raw/ can include the directory name in its relative paths.
    base = package if source != package and relative.parts[0].casefold() == source.name.casefold() else source
    path = base.joinpath(*relative.parts)
    check_source(path, source)
    return path


def source_entries(folder, root):
    entries = sorted(folder.iterdir(), key=lambda p: (p.name.casefold(), p.name))
    paths = [p for p in entries if not p.name.startswith((".", "~$"))
             and (p.suffix.lower() == ".raw" or
                  p.suffix.lower() in {".json", ".csv", ".xlsx"} and not REPORT_NAME.search(p.stem))]
    for path in paths:
        check_source(path, root)
    return paths


def input_folders(root):
    pending = [root]
    while pending:
        folder = pending.pop()
        if (folder / "run_receipt.json").is_file() and (folder / "scientific.json").is_file():
            continue
        review = folder / "input_review.json"
        if review.is_file():
            check_source(review, root)
            document = read_json(review)
            if isinstance(document, dict) and document.get("schema") == "uplc-input-review-v1":
                continue
        yield folder
        for path in sorted(folder.iterdir(), reverse=True):
            if (not path.is_dir() or path.suffix.lower() == ".raw" or path.name.startswith(".")
                    or REPORT_NAME.search(path.name)):
                continue
            attrs = path.lstat()
            if stat.S_ISLNK(attrs.st_mode) or getattr(attrs, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                raise ValueError(f"Linked input directory requires an independent input copy: {path}")
            pending.append(path)


def acquisition_key(path, root):
    return path.relative_to(root).with_name(injection_name(path)).as_posix().casefold()


def discover_acquisitions(paths, root, numeric_json=None):
    acquisitions = {}
    for path in paths:
        if path.suffix.lower() == ".raw" and (path.is_dir() or path.is_file()):
            check_raw_contents(path)
            row = {"format": "raw", "data_file": path.relative_to(root).as_posix()}
            method = raw_method(path)
            if method:
                row["method_id"] = method
            key = acquisition_key(path, root)
            if key in acquisitions:
                raise ValueError(f"Ambiguous acquisition names for {key}; supply a batch manifest.")
            acquisitions[key] = row
    for path in paths:
        if not path.is_file():
            continue
        suffix = path.suffix.lower()
        if suffix == ".csv":
            try:
                row = csv_source(path)
            except UnicodeDecodeError as error:
                raise ValueError(f"Expected UTF-8 CSV: {path.name}") from error
        elif suffix == ".json":
            if numeric_json is None:
                document = read_json(path)
                row = dac_source(document) if isinstance(document, dict) else None
            else:
                row = numeric_json.get(path)
        else:
            continue
        if row is None:
            continue
        key = acquisition_key(path, root)
        previous = acquisitions.get(key, {})
        if previous and (previous["format"] != "raw" or "path" in previous):
            raise ValueError(f"Multiple numeric exports for {key}; select them in a manifest.")
        if previous.get("method_id") and row.get("method_id") not in (None, previous["method_id"]):
            raise ValueError(f"Conflicting method IDs for {path.name}; verify the acquisition mapping.")
        relative = path.relative_to(root).as_posix()
        acquisitions[key] = {**previous, **row, "data_file": previous.get("data_file", relative), "path": relative}
    return acquisitions


def package_layout(source):
    raw_names = {"原始数据", "raw_data", "raw"}
    def raw_dirs(folder):
        return [p for p in folder.iterdir() if p.name.casefold() in raw_names
                and p.is_dir() and p.resolve().is_relative_to(source)]
    choices = raw_dirs(source)
    if not choices and not any(p.suffix for p in source.iterdir() if p.is_file() or p.suffix.lower() == ".raw"):
        wrappers = [p for p in source.iterdir() if not p.name.startswith(".") and not REPORT_NAME.search(p.name)
                    and p.is_dir() and p.resolve().is_relative_to(source)]
        if len(wrappers) == 1:
            choices = raw_dirs(wrappers[0])
    if len(choices) > 1:
        raise ValueError(f"Multiple raw input directories in {source}; supply an explicit manifest.")
    if choices:
        return choices[0], choices[0].parent
    return source, source


def load_batch(source_path):
    source = Path(source_path).resolve()
    suffix = source.suffix.lower()
    if source.is_file() and suffix == ".json":
        manifest = read_json(source)
        if isinstance(manifest, dict) and isinstance(manifest.get("samples"), list):
            return checked_manifest(manifest, source.parent)
        metadata = dac_source(manifest) if isinstance(manifest, dict) else None
        if metadata is None:
            raise ValueError(f"Expected a batch manifest with a samples list or numeric DAC export: {source}")
    elif source.exists() and suffix == ".raw":
        check_raw_contents(source)
        metadata = {"format": "raw"}
        if method := raw_method(source):
            metadata["method_id"] = method
    elif source.is_file() and suffix == ".csv":
        metadata = csv_source(source)
        if metadata is None:
            raise ValueError(f"Expected a numeric trace CSV; for a sample table, supply its acquisition directory: {source}")
    else:
        metadata = None
    if metadata is not None:
        name = injection_name(source)
        sample = {**metadata, "data_file": source.name, "sample_id": name,
                  "injection_id": name, "sample_id_source": "filename"}
        return {"layout": "individual", "layout_source": "directory_default", "samples": [sample]}, source.parent
    if not source.is_dir():
        raise ValueError(f"Expected an input directory or JSON batch manifest: {source}")
    allowed = source
    # Keep an explicit top-level manifest with its relative paths. Check all candidate peers below.
    direct_manifests = [p for p in source.iterdir() if p.is_file() and p.suffix.lower() == ".json"
                        and p.stem.casefold().replace("-", "_") in MANIFEST_NAMES]
    if direct_manifests:
        package = source
    else:
        source, package = package_layout(source)
    entries = [p for folder in input_folders(allowed) for p in source_entries(folder, allowed)]
    json_files = [p for p in entries if p.is_file() and p.suffix.lower() == ".json"]
    manifests, numeric_json = [], {}
    for path in json_files:
        check_source(path, allowed)
        document = read_json(path)
        named = path.stem.casefold().replace("-", "_") in MANIFEST_NAMES
        samples = document.get("samples") if isinstance(document, dict) else None
        if named or isinstance(samples, list) and ("layout" in document or "task" in document
                or any(isinstance(s, dict) and any(FIELDS.get(k.strip().casefold(), k.strip()) in ("data_file", "path")
                                                   for k in s) for s in samples)):
            if not isinstance(samples, list):
                raise ValueError(f"Expected a batch manifest with a samples list: {path}")
            manifests.append((path, document))
        elif isinstance(document, dict):
            numeric_json[path] = dac_source(document)
    if len(manifests) > 1:
        names = ", ".join(p.name for p, _ in manifests)
        raise ValueError(f"Multiple batch manifests; select one explicitly: {names}")
    if manifests:
        manifest_path, document = manifests[0]
        return checked_manifest(document, manifest_path.parent, allowed)

    if source != allowed:
        outside = [p for p in entries if not p.is_relative_to(source)]
        extras = discover_acquisitions(outside, allowed, numeric_json)
        if extras:
            filename = next(iter(extras.values()))["data_file"]
            raise ValueError(f"Acquisition outside inferred raw directory: {filename}; supply an explicit batch manifest.")
    acquisitions = discover_acquisitions([p for p in entries if p.is_relative_to(source)], source, numeric_json)
    trace_paths = {source / row["path"] for row in acquisitions.values() if row["format"] == "trace_csv"}

    mappings = []
    target_maps = []
    mapping_paths = [p for p in entries if p.is_file() and p.suffix.lower() in {".xlsx", ".csv"}
                     and p not in trace_paths]
    for path in mapping_paths:
        check_source(path, allowed)
        if path.suffix.lower() == ".csv":
            with path.open(encoding="utf-8-sig", newline="") as stream:
                mapping = mapping_table(csv.reader(stream), path)
        else:
            target_map = target_well_map(path, source, package)
            if target_map is not None:
                target_maps.append(target_map)
                continue
            mapping = worksheet_mapping(path)
            if mapping is None:
                mapping = grid_mapping(path, acquisitions)
                if mapping is not None:
                    explicit_standards(package, acquisitions, mapping[0], allowed)
        if mapping is not None:
            mappings.append((path, *mapping))
    if len(mappings) + len(target_maps) > 1:
        raise ValueError("Multiple sample mapping tables; select the inputs with a batch manifest.")
    if target_maps:
        mapped = {s["data_file"].casefold() for s in target_maps[0]["samples"]}
        actual = {r["data_file"].casefold() for r in acquisitions.values()}
        if extra := actual - mapped:
            raise ValueError(f"Acquisition missing from target well map: {sorted(extra)[0]}")
        return target_maps[0], source
    manifest = {"layout": "individual", "samples": []}
    if mappings:
        book, rows, notes = mappings[0]
        manifest.update(source_workbook=str(book) if book.parent != source else book.name, source_notes=notes)
        seen = set()
        derived = derived_equivalents(rows, notes)
        mapped_paths = [mapped_path(row["data_file"], source, package) for row in rows]
        by_filename = {}
        for acquisition in acquisitions.values():
            for field in ("data_file", "path"):
                if field in acquisition:
                    location = source / acquisition[field]
                    by_filename.setdefault(location.name.casefold(), set()).add(location)
        for row, path in zip(rows, mapped_paths):
            if len(PureWindowsPath(row["data_file"]).parts) == 1 and not path.exists():
                matches = by_filename.get(path.name.casefold(), set())
                if len(matches) > 1:
                    raise ValueError(f"Ambiguous mapped filename {path.name}; supply relative acquisition paths.")
                if matches:
                    path, = matches
            filename = path.relative_to(source).as_posix()
            key = acquisition_key(path, source)
            if key in seen:
                raise ValueError(f"Duplicate mapped acquisition {filename} in {book.name}")
            seen.add(key)
            acquisition = acquisitions.pop(key, {})
            if acquisition and filename.casefold() not in {
                acquisition["data_file"].casefold(), acquisition.get("path", "").casefold()
            }:
                raise ValueError(f"Mapped file {filename} differs from discovered file for the same injection.")
            if row.get("method_id") and acquisition.get("method_id") not in (None, row["method_id"]):
                raise ValueError(f"Conflicting mapping and acquisition method IDs for {filename}")
            verify_format(row.get("format"), acquisition.get("format"), filename)
            record = {**acquisition, **row, "injection_id": row.get("injection_id", injection_name(path)),
                      "data_file": acquisition.get("data_file", filename)}
            conditions = record.get("conditions", {})
            for field in sorted(derived):
                if record.get("role") == "reaction" and field in conditions:
                    record.setdefault("supplementary_conditions", {})[field] = conditions.pop(field)
            if conditions:
                record["conditions"] = {k: int(v) if isinstance(v, float) and v.is_integer() else v
                                        for k, v in sorted(conditions.items())}
            manifest["samples"].append(record)
        if any(row.get("well") or row.get("plate_id") for row in rows):
            manifest["layout"] = "plate"
    else:
        manifest["layout_source"] = "directory_default"
    for row in acquisitions.values():
        name = injection_name(Path(row["data_file"]))
        record = {**row, "sample_id": name, "sample_id_source": "filename", "injection_id": name}
        if mappings:
            record.update(role="unknown", mapping_status="not_in_sample_table")
        manifest["samples"].append(record)
    if not manifest["samples"]:
        raise ValueError(f"No input manifest, RAW acquisitions, trace CSV or numeric DAC exports found in {source}")
    return manifest, source
