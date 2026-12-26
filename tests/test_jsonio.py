"""Strict parsing and canonical form (sections 2 and 11)."""

import json
import random

import pytest

from qcert import jsonio
from qcert.errors import Invalid


def spec_canonical(v) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")


def random_value(rng, depth=0):
    kind = rng.randrange(7 if depth < 4 else 5)
    if kind == 0:
        return rng.choice([None, True, False])
    if kind in (1, 2):
        return rng.choice([0, -1, 2**53 - 1, -(2**53) + 1, rng.randrange(-10**6, 10**6)])
    if kind in (3, 4):
        alphabet = 'ab"\\/\b\f\n\r\t\x00\x1f\x7f é€😀\u2028'
        return "".join(rng.choice(alphabet) for _ in range(rng.randrange(6)))
    if kind == 5:
        return [random_value(rng, depth + 1) for _ in range(rng.randrange(4))]
    return {"".join(rng.choice("abZ_\"\\ ~") for _ in range(rng.randrange(1, 4))): random_value(rng, depth + 1)
            for _ in range(rng.randrange(4))}


def test_canonical_matches_spec_formula_and_roundtrips():
    rng = random.Random(1)
    for _ in range(500):
        value = random_value(rng)
        data = jsonio.canonical(value)
        assert data == spec_canonical(value)
        assert jsonio.parse(data) == value
        assert jsonio.parse(json.dumps(value, indent=2).encode()) == value


def test_canonical_known_vector():
    value = {"b": [1, -2, "x"], "a": {"z": None, "A": True}, "c": "\u00e9\n\u0001"}
    assert jsonio.canonical(value) == b'{"a":{"A":true,"z":null},"b":[1,-2,"x"],"c":"\xc3\xa9\\n\\u0001"}'


@pytest.mark.parametrize("text", [
    b"", b"{", b"[1,]", b'{"a":1,}', b"nul", b'{"a" 1}', b"{} x", b"'a'",
    b'{"a":1,"a":1}', b'{"a":{"b":1,"b":2}}',  # duplicate keys
    b"1.0", b"1e3", b"[1E0]", b"-0.0", b"NaN", b"[Infinity]", b"-Infinity",  # floats
    b"9007199254740992", b"-9007199254740992", b"1" + b"0" * 5000,  # |v| >= 2^53
    b'{"\xc3\xa9":1}', b'{"\\u00e9":1}',  # non-ASCII keys
    b'\xef\xbb\xbf{}', b'"\xff"', b'"\\ud800"', b'"a\nb"', b"01",
])  # fmt: skip
def test_parse_rejects(text):
    with pytest.raises(Invalid) as info:
        jsonio.canonical(jsonio.parse(text))
    assert info.value.code == "malformed"


def test_parse_accepts_boundary_values():
    assert jsonio.parse(b" [9007199254740991, -9007199254740991, -0] ") == [2**53 - 1, -(2**53) + 1, 0]
    assert jsonio.parse(b'"\\ud83d\\ude00"') == "\U0001f600"


@pytest.mark.parametrize("opener,closer", [(b"[", b"]"), (b'{"a":', b"}")])
def test_depth_limit(opener, closer):
    def nested(depth):
        return opener * depth + b"1" + closer * depth

    assert jsonio.parse(nested(32)) is not None
    for depth in (33, 1000, 200_000):
        with pytest.raises(Invalid):
            jsonio.parse(nested(depth))
    with pytest.raises(Invalid):
        jsonio.parse(b"[" * 200_000)


def test_brackets_inside_strings_do_not_count():
    assert jsonio.parse(b'["' + b"[" * 100 + b'\\"{{{"]') == ["[" * 100 + '"{{{']
