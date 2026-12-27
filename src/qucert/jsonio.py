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

# The next bracket or string delimiter.  A single character class: no
# backtracking, so the scan below is linear in the size of the input.
_STRUCTURAL = re.compile(rb'[\[\]{}"]')


def _check_depth(data: bytes) -> None:
    """Refuse nesting deeper than MAX_DEPTH before the (recursive) parser runs.

    Brackets are counted outside string literals.  On any prefix that is valid
    JSON this tokenises exactly as a JSON parser does, so the depth counted
    here is at least the depth the real parser reaches before it stops.  The
    scan is linear for every input: a closing quote is found with bytes.find,
    and the backslashes before it are counted once (an odd number escapes it).
    """
    depth = 0
    pos = 0
    while True:
        match = _STRUCTURAL.search(data, pos)
        if match is None:
            return
        first = data[match.start()]
        pos = match.end()
        if first == 0x22:  # a string: skip to its closing quote
            while True:
                end = data.find(b'"', pos)
                if end < 0:
                    return  # unterminated string: the parser rejects the text
                run = end
                while run > pos and data[run - 1] == 0x5C:
                    run -= 1
                pos = end + 1
                if (end - run) % 2 == 0:
                    break
        elif first in b"[{":
            depth += 1
            if depth > MAX_DEPTH:
                raise malformed(f"JSON nesting deeper than {MAX_DEPTH}")
        else:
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


_FLUSH = 1 << 16  # pieces held before a streaming consumer is handed them


def _emit(value, out: list, drain=None) -> None:
    """Append the canonical form of `value` to `out`, piece by piece.  With `drain`, a function that
    consumes and empties `out`, the pieces are handed over as they accumulate."""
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
            _emit(item, out, drain)
            if drain is not None and len(out) >= _FLUSH:
                drain(out)
        out.append("]")
    elif isinstance(value, dict):
        out.append("{")
        for i, key in enumerate(sorted(value)):  # keys are ASCII: code point order = byte order
            if i:
                out.append(",")
            _emit(key, out)
            out.append(":")
            _emit(value[key], out, drain)
            if drain is not None and len(out) >= _FLUSH:
                drain(out)
        out.append("}")
    else:
        raise malformed("value is not JSON")


def _encode(pieces: list) -> bytes:
    try:
        return "".join(pieces).encode("utf-8")
    except UnicodeEncodeError:  # a lone surrogate written as \udXXX
        raise malformed("string is not valid Unicode") from None


def canonical(value) -> bytes:
    """RFC 8785 canonical form of a parsed value (section 2)."""
    out: list = []
    _emit(value, out)
    return _encode(out)


def sha256_hex(value) -> str:
    """SHA-256 of the canonical form, hashed as it is produced: the canonical form of a large value
    (a 64 MiB certificate) is never held in memory as a whole."""
    digest = hashlib.sha256()

    def drain(pieces: list) -> None:
        digest.update(_encode(pieces))
        pieces.clear()

    out: list = []
    _emit(value, out, drain)
    drain(out)
    return digest.hexdigest()
