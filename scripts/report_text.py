"""Shared typefaces and localized display strings for workbook and evidence pages."""
import json
import os
import unicodedata
from functools import lru_cache
from itertools import groupby
from pathlib import Path

from canonical import file_sha256


TASKS = {
    "known_target": ("已知目标检出与定量", "Known-target quantitation"),
    "candidate_comparison": ("理论目标候选筛查", "Theoretical candidate screening"),
    "feature_tracking": ("未知峰追踪与条件比较", "Feature tracking and condition comparisons"),
    "structure_hypothesis": ("结构假说与分离优先级", "Structural hypotheses and isolation priority"),
}
FONTS = {
    "KaiTi": ("simkai.ttf", "95b3e69321f4e55f6ecf36b29d1e31a0c1205acfde0117df6472a17494c3cbd2"),
    "Times New Roman": ("times.ttf", "0bf1b21b27b370039b60eca23d532c3fe3fb308750d8f13816db70a6cb666804"),
}
RECEIPT = "reproduce/results/receipt.json"


def language(sheet):
    lang = sheet.get("report_language", sheet.get("language", "zh"))
    if lang not in ("zh", "en"):
        raise ValueError(f"unsupported report language: {lang}")
    return lang


def localized(lang, zh, en):
    return zh if lang == "zh" else en


def printable(value):
    if value is None:
        return ""
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(", ", ": "))
    if isinstance(value, (list, tuple)):
        return "\n".join(printable(item) for item in value)
    return str(value)


def enum_text(dictionary, field, value, lang):
    spec = dictionary["fields"].get(field, [])
    if len(spec) >= 7 and isinstance(value, str):
        labels = dictionary["enums"].get(spec[6], {}).get(value)
        if labels:
            return labels[lang == "en"]
    return value


@lru_cache(maxsize=1)
def font_profile():
    from fontTools.ttLib import TTFont
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont as PdfFont

    root = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    coverage = {}
    for name, (filename, expected) in FONTS.items():
        path = root / filename
        if not path.is_file() or file_sha256(path) != expected:
            raise ValueError(f"layout outside registered font profile: {name} ({filename})")
        with TTFont(path, lazy=True) as font:
            coverage[name] = set(font.getBestCmap())
        pdfmetrics.registerFont(PdfFont(name, str(path)))
    return coverage


@lru_cache(maxsize=4096)
def face(char):
    # 中文标点与汉字同用楷体，西文数字、单位及数学符号使用 Times。
    name = "KaiTi" if unicodedata.east_asian_width(char) in ("W", "F") else "Times New Roman"
    if char not in "\n\r\t" and ord(char) not in font_profile()[name]:
        raise ValueError(f"font coverage: {name} lacks U+{ord(char):04X} ({char})")
    return name


def runs(text):
    return [(name, "".join(chars)) for name, chars in groupby(str(text), face)]
