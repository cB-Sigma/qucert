"""Strict JSON reading and RFC 8785 canonical form (spec sections 2 and 11).

Certificates are hostile input.  Python's json module accepts floats, NaN and
duplicate keys by default; every such leniency is switched off here.
"""

from __future__ import annotations

import hashlib
import json
import re

from .errors import malformed

MAX_DEPTH = 32  # section 11: JSON nesting depth
_INT_BOUND = 2**53  # section 2: every JSON number v has |v| < 2^53

# A string literal or a bracket.  On any prefix that is valid JSON this
# tokenises exactly as a JSON parser does, so the depth counted here is at
# least the depth the real parser reaches before it stops.
_TOKEN = re.compile(rb'"(?:[^"\\]|\\.)*"|[\[\]{}]', re.S)


def _check_depth(data: bytes) -> None:
    depth = 0
    for match in _TOKEN.finditer(data):
        first = data[match.start()]
        if first in b"[{":
            depth += 1
            if depth > MAX_DEPTH:
                raise malformed(f"JSON nesting deeper than {MAX_DEPTH}")
        elif first in b"]}":
            depth -= 1


def _parse_int(text: str) -> int:
    if len(text) > 17:  # 2^53 has 16 digits; also keeps int() cheap
        raise malformed("JSON number out of range (|v| must be < 2^53)")
    value = int(text)
    if abs(value) >= _INT_BOUND:
        raise malformed("JSON number out of range (|v| must be < 2^53)")
    return value


def _reject_number(text: str):
    raise malformed("JSON numbers must be integers without fraction or exponent")


def _object(pairs: list) -> dict:
    out = {}
    for key, value in pairs:
        if key in out:
            raise malformed("duplicate object key")
        if not key.isascii():
            raise malformed("object keys must be ASCII")
        out[key] = value
    return out


def parse(data: bytes):
    """Parse certificate bytes into dict/list/str/int/bool/None, or raise Invalid."""
    if data.startswith(b"\xef\xbb\xbf"):
        raise malformed("byte-order mark")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise malformed("not UTF-8") from None
    _check_depth(data)
    try:
        return json.loads(
            text,
            parse_int=_parse_int,
            parse_float=_reject_number,
            parse_constant=_reject_number,
            object_pairs_hook=_object,
        )
    except RecursionError:
        raise malformed("JSON nesting too deep") from None
    except ValueError as exc:  # json.JSONDecodeError
        raise malformed(f"not JSON: {str(exc)[:120]}") from None


_ESCAPES = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}
_NEEDS_ESCAPE = re.compile(r'[\x00-\x1f"\\]')


def _escape(match: re.Match) -> str:
    ch = match.group()
    return _ESCAPES.get(ch) or f"\\u{ord(ch):04x}"


def _emit(value, out: list) -> None:
    if value is None:
        out.append("null")
    elif value is True:
        out.append("true")
    elif value is False:
        out.append("false")
    elif isinstance(value, int):
        if abs(value) >= _INT_BOUND:
            raise malformed("JSON number out of range")
        out.append(str(value))
    elif isinstance(value, str):
        out.append('"' + _NEEDS_ESCAPE.sub(_escape, value) + '"')
    elif isinstance(value, list):
        out.append("[")
        for i, item in enumerate(value):
            if i:
                out.append(",")
            _emit(item, out)
        out.append("]")
    elif isinstance(value, dict):
        out.append("{")
        for i, key in enumerate(sorted(value)):  # keys are ASCII: code point order = byte order
            if i:
                out.append(",")
            _emit(key, out)
            out.append(":")
            _emit(value[key], out)
        out.append("}")
    else:
        raise malformed("value is not JSON")


def canonical(value) -> bytes:
    """RFC 8785 canonical form of a parsed value (section 2)."""
    out: list = []
    _emit(value, out)
    try:
        return "".join(out).encode("utf-8")
    except UnicodeEncodeError:  # a lone surrogate written as \udXXX
        raise malformed("string is not valid Unicode") from None


def sha256_hex(value) -> str:
    return hashlib.sha256(canonical(value)).hexdigest()
