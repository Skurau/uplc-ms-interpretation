"""Portable structured identities for the independent-v1 contract."""
import hashlib
import json
import math
import unicodedata
from pathlib import Path


def controlled(text):
    text.encode("utf-8", "strict")
    return unicodedata.normalize("NFC", text.replace("\r\n", "\n").replace("\r", "\n"))


def _unique(pairs):
    out = {}
    for key, value in pairs:
        key = controlled(key)
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def normalize(value):
    if isinstance(value, dict):
        return _unique((k, normalize(v)) for k, v in value.items())
    if isinstance(value, list):
        return [normalize(x) for x in value]
    return controlled(value) if isinstance(value, str) else value


def load_json(path):
    def nonfinite(token):
        raise ValueError(f"non-finite JSON value: {token}")

    raw = json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=_unique,
                     parse_constant=nonfinite)
    result = normalize(raw)
    jcs(result)  # Reject unsafe integers and overflowing numeric literals on input.
    return result


def _number(value):
    if isinstance(value, int):
        if abs(value) > 2**53 - 1:
            raise ValueError("encode exact integers outside the JCS safe range as decimal strings")
        return str(value)
    if not math.isfinite(value):
        raise ValueError("JCS numbers must be finite")
    if value == 0:
        return "0"
    # repr chooses the shortest round-tripping binary64 decimal; ECMAScript
    # uses a different threshold for switching it to exponent notation.
    sign = "-" if value < 0 else ""
    mantissa, _, exponent = repr(abs(value)).partition("e")
    integer, _, fraction = mantissa.partition(".")
    digits = integer + fraction
    point = len(integer) + int(exponent or "0")
    while digits.startswith("0"):
        digits = digits[1:]
        point -= 1
    digits = digits.rstrip("0")
    if -6 < point <= 21:
        if point <= 0:
            return sign + "0." + "0" * -point + digits
        return sign + (digits + "0" * (point - len(digits)) if point >= len(digits)
                       else digits[:point] + "." + digits[point:])
    return sign + digits[0] + ("." + digits[1:] if len(digits) > 1 else "") + f"e{point - 1:+d}"


def jcs(value):
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return _number(value)
    if isinstance(value, str):
        value.encode("utf-8", "strict")
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, list):
        return "[" + ",".join(jcs(x) for x in value) + "]"
    if isinstance(value, dict):
        keys = sorted(value, key=lambda key: key.encode("utf-16-be"))
        return "{" + ",".join(jcs(k) + ":" + jcs(value[k]) for k in keys) + "}"
    raise ValueError(f"unsupported JCS type: {type(value).__name__}")


def digest(domain, payload):
    data = jcs(normalize(["uplc-ms/independent-v1", domain, payload])).encode("utf-8")
    return hashlib.sha256(data).hexdigest()


def stable_id(namespace, key):
    return namespace + ":" + digest("id/" + namespace, key)


def file_sha256(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()
