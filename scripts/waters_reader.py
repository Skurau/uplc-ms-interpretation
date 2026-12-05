"""Identify a supplied numeric source or read one Waters acquisition with DAC."""
import csv
import json
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


def detect_source(path: Path) -> str:
    path = Path(path)
    if path.is_dir() and path.suffix.lower() == ".raw" and (path / "_FUNCTNS.INF").is_file():
        return "waters_raw"
    if path.is_file() and path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as stream:
            fields = csv.DictReader(stream).fieldnames or []
        if {"channel_id", "detector", "rt_min", "intensity"} <= set(fields):
            return "trace_csv"
    if path.is_file() and path.suffix.lower() == ".json":
        document = json.loads(path.read_text(encoding="utf-8-sig"))
        if isinstance(document, dict) and isinstance(document.get("functions"), list):
            return "dac_json"
    raise ValueError(f"unsupported or incomplete chromatographic source: {path}")


def read_raw(raw: Path, destination: Path, *, candidate_plan=None, keep_profile=False) -> tuple[Path, Path | None]:
    """Export one explicit RAW to a new directory, compatible with dac_traces."""
    raw, destination = Path(raw).resolve(strict=True), Path(destination).resolve()
    if detect_source(raw) != "waters_raw":
        raise ValueError(f"expected a Waters RAW directory: {raw}")
    if destination.exists():
        raise FileExistsError(destination)
    if any(part.suffix.lower() == ".raw" for part in (destination, *destination.parents)):
        raise ValueError("export destination must be outside RAW directories")
    if os.name != "nt":
        raise OSError("Waters RAW requires 32-bit Windows PowerShell and registered Waters DAC")
    windows = Path(os.environ["SystemRoot"])
    system = windows / "SysWOW64" if (windows / "SysWOW64").is_dir() else windows / "System32"
    powershell = system / "WindowsPowerShell/v1.0/powershell.exe"
    script = Path(__file__).with_name("read_waters.ps1")
    command = [str(powershell), "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass",
               "-File", str(script), "-RawPath", str(raw), "-OutputDir", str(destination)]
    if candidate_plan is None:
        proc = subprocess.run(command, capture_output=True)
    else:
        with TemporaryDirectory(dir=destination.parent) as work:
            plan_file = Path(work) / "ions.json"
            plan_file.write_text(json.dumps(candidate_plan, allow_nan=False), encoding="ascii")
            command += ["-CandidatePlan", str(plan_file)]
            if keep_profile:
                command.append("-KeepProfile")
            proc = subprocess.run(command, capture_output=True)
    if proc.returncode:
        detail = proc.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"Waters DAC export failed for {raw.name}: {detail}")
    profile = destination / "scans.bin"
    if candidate_plan is not None and not keep_profile:
        return destination / "candidate_channels.json", None
    return destination / "channels.json", profile if profile.stat().st_size else None
