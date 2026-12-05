"""Write the public conda package URLs for the runtime dependency closure."""
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlparse


def write_explicit(path):
    metadata = Path(sys.prefix) / "conda-meta"
    packages = {}
    for source in metadata.glob("*.json"):
        row = json.loads(source.read_text(encoding="utf-8"))
        packages[row["name"]] = row
    pending = ["python", "numpy", "scipy", "rdkit", "reportlab", "fonttools", "pillow", "charset-normalizer"]
    included = set()
    lines = []
    while pending:
        name = pending.pop()
        if name in included:
            continue
        row = packages[name]
        included.add(name)
        for dep in row.get("depends", []):
            key = re.split(r"[\s<>=!]", dep, maxsplit=1)[0]
            if not key.startswith("__") and key not in included:
                pending.append(key)
        channel = urlparse(row["channel"])
        # Only public registry roots, never signed package or credential-bearing URLs.
        if channel.netloc != "conda.anaconda.org" or channel.scheme != "https" or not re.fullmatch(
                r"/conda-forge/(win-64|noarch)", channel.path):
            raise ValueError(f"package {name} is outside the registered public channel")
        if not re.fullmatch(r"[\w.+-]+\.(conda|tar\.bz2)", row["fn"]) or not re.fullmatch(r"[a-f0-9]{32}", row["md5"]):
            raise ValueError(f"invalid conda record: {name}")
        lines.append(f"{channel.geturl()}/{row['fn']}#{row['md5']}")
    path.write_text("# platform: win-64\n@EXPLICIT\n" + "\n".join(sorted(lines)) + "\n", encoding="utf-8")

