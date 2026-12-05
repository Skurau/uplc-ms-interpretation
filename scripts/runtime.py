"""Local runtime binding and portable package verification for the single entry point."""
import hashlib
import importlib.metadata as metadata
import json
import os
import platform
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERSION = "2.0.0"
CONFIG = {
    "MKL_CBWR": "COMPATIBLE", "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1", "OPENBLAS_CORETYPE": "Nehalem",
    "NPY_DISABLE_CPU_FEATURES": "X86_V3", "NUMEXPR_NUM_THREADS": "1",
    "OPENPYXL_LXML": "False", "OPENPYXL_DEFUSEDXML": "False",
}
DISTRIBUTIONS = ("numpy", "scipy", "reportlab", "fonttools", "pillow", "rdkit", "charset-normalizer")


def bootstrap():
    os.environ.update(CONFIG)
    sys.dont_write_bytecode = True
    wheels = sorted((ROOT / "wheelhouse").glob("*.whl"))
    sys.path[:0] = [str(w) for w in wheels]


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def members():
    included = ("scripts", "assets", "references", "tests", "wheelhouse", "agents")
    files = [ROOT / "SKILL.md"]
    for directory in included:
        files.extend(f for f in (ROOT / directory).rglob("*") if f.is_file()
                     and "__pycache__" not in f.parts and f.suffix != ".pyc")
    return {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(files)}


def checked_release():
    from canonical import digest, load_json
    receipt = load_json(ROOT / "release.json")
    expected = receipt["release_sha256"]
    document = {k: v for k, v in receipt.items() if k != "release_sha256"}
    if digest("release", document) != expected:
        raise ValueError("release.json digest mismatch")
    actual = members()
    for name in sorted(actual.keys() | document["members"].keys()):
        if actual.get(name) != document["members"].get(name):
            raise ValueError("release member mismatch: " + name)
    return receipt


def distribution_identity(name):
    dist = metadata.distribution(name)
    entries = []
    for rel in sorted(dist.files or (), key=str):
        if rel.suffix.lower() not in {".py", ".dll", ".pyd", ".so", ".ttf", ".cfg", ".dat", ".json", ".txt"}:
            continue
        if ".." in rel.parts or any(x in {"__pycache__", "tests"} for x in rel.parts):
            continue
        path = Path(dist.locate_file(rel))
        if path.is_file():
            entries.append((rel.as_posix(), sha(path)))
    if not entries:
        raise ValueError(f"No distribution contents recorded for {name}")
    return {"version": dist.version, "content_sha256": hashlib.sha256(
        json.dumps(entries, ensure_ascii=True, separators=(",", ":")).encode()).hexdigest()}


def environment_profile():
    base = Path(sys.base_prefix)
    names = ["python*.dll", "vcruntime*.dll", "Library/bin/libblas.dll",
             "Library/bin/liblapack.dll", "Library/bin/libcblas.dll", "Library/bin/mkl*.dll",
             "Library/bin/libiomp*.dll", "Library/bin/freetype.dll", "Library/bin/boost*.dll",
             "Library/bin/RDKit*.dll", "Library/bin/libopenblas*.dll", "DLLs/*.pyd"]
    native = {p.relative_to(base).as_posix(): sha(p) for pat in names for p in sorted(base.glob(pat))}
    return {"python": sys.version, "python_binary": sha(sys.executable), "system": platform.system(),
            "machine": platform.machine(), "pointer_bits": struct.calcsize("P") * 8, "numerical_env": CONFIG,
            "dependencies": {n: distribution_identity(n) for n in DISTRIBUTIONS}, "native": native}


def font_profile():
    directory = Path(os.environ.get("WINDIR", "/missing")) / "Fonts"
    return {name: sha(directory / name) if (directory / name).is_file() else None
            for name in ("simkai.ttf", "times.ttf", "timesbd.ttf", "timesi.ttf", "timesbi.ttf")}


def waters_profile():
    if os.name != "nt":
        return {}
    import winreg
    def reg(path):
        with winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, path, 0, winreg.KEY_READ | winreg.KEY_WOW64_32KEY) as key:
            return winreg.QueryValueEx(key, None)[0]
    result = {}
    for name in ("DACFunctionInfo", "DACSpectrum", "DACScanStats", "DACChromatogram", "DACExperimentInfo"):
        try:
            cls = reg(fr"{name}.{name}\CLSID")
            path = Path(os.path.expandvars(reg(fr"CLSID\{cls}\InprocServer32")).strip('"'))
            result[name] = {"file": path.name, "sha256": sha(path), "bits": 32}
        except (OSError, ValueError):
            continue
    return result


def local_machine():
    return {"hostname": platform.node(), "processor": platform.processor(),
            "cpu": os.environ.get("PROCESSOR_IDENTIFIER", ""), "platform": platform.platform()}

