"""The specification's own examples (section 14)."""

import pytest

import qucert
from helpers import EXAMPLES

VALID = sorted(p.name for p in EXAMPLES.glob("*.json"))
INVALID = {
    "bell-wrong-target.json": "not_proven",
    "angle-not-on-grid.json": "angle_rule",
    "tampered-circuit.json": "hash_mismatch",
}


def test_example_set_is_complete():
    assert len(VALID) == 6
    assert {p.name for p in (EXAMPLES / "invalid").glob("*.json")} == set(INVALID)


@pytest.mark.parametrize("name", VALID)
def test_valid_examples(name):
    result = qucert.check(EXAMPLES / name)
    assert (result.status, result.reason) == ("valid", None), result.message
    assert result.ok and result.exit_code == 0


@pytest.mark.parametrize("name,reason", sorted(INVALID.items()))
def test_invalid_examples(name, reason):
    result = qucert.check(EXAMPLES / "invalid" / name)
    assert (result.status, result.reason) == ("invalid", reason)
    assert result.exit_code == 1


def test_report_contents():
    report = qucert.check(EXAMPLES / "rz-vs-t-float-pass.json").report
    assert report["ring_order"] == 16 and report["scope"] == "float"
    assert report["max_k"] == 10 and report["float_angles"] == 1
    assert report["delta"].startswith("3.06") and report["delta"].endswith("e-17")
    assert report["circuits"]["b"]["sha256"].startswith("47383c3e")
    assert report["circuits"]["a"]["source_compared"] is False
    assert "Not checked" in report["note"]


def test_api_accepts_object_bytes_and_path():
    path = EXAMPLES / "bell-state-pass.json"
    import json

    assert qucert.check(str(path)).ok
    assert qucert.check(path.read_bytes()).ok
    assert qucert.check(json.loads(path.read_text())).ok
    assert qucert.check({"x": 1.5}).reason == "malformed"
    assert qucert.check({"x": float("nan")}).reason == "malformed"
    assert qucert.check([1, 2]).reason == "malformed"
    with pytest.raises(OSError):
        qucert.check("/nonexistent/file.json")
