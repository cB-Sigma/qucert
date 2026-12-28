"""Command line and exit codes (section 10)."""

import json
import subprocess
import sys

import pytest

from qucert import __version__
from qucert.cli import main
from helpers import EXAMPLES

GOOD = str(EXAMPLES / "bell-state-pass.json")
BAD = str(EXAMPLES / "invalid" / "bell-wrong-target.json")


def run(capsys, *args):
    code = main(list(args))
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def test_exit_codes(capsys, tmp_path):
    assert run(capsys, "check", GOOD) == (0, f"{GOOD}: valid\n", "")
    code, out, _ = run(capsys, "check", BAD)
    assert code == 1 and "invalid (not_proven)" in out
    future = tmp_path / "v2.json"
    future.write_text('{"qucert_version": "2.0"}')
    code, out, _ = run(capsys, "check", str(future))
    assert code == 2 and "unsupported (version)" in out
    code, out, err = run(capsys, "check", str(tmp_path / "missing.json"))
    assert code == 3 and out == "" and "missing.json" in err
    code, out, err = run(capsys, "check", str(tmp_path))  # a directory
    assert code == 3
    # several files: the worst result decides (3 > 1 > 2 > 0)
    assert run(capsys, "check", GOOD, GOOD)[0] == 0
    assert run(capsys, "check", GOOD, str(future))[0] == 2
    assert run(capsys, "check", str(future), BAD, GOOD)[0] == 1
    assert run(capsys, "check", BAD, str(tmp_path / "missing.json"), GOOD)[0] == 3


def test_json_output(capsys):
    code, out, _ = run(capsys, "check", "--json", GOOD, BAD)
    assert code == 1
    first, second = (json.loads(line) for line in out.splitlines())
    assert first["file"] == GOOD and first["status"] == "valid" and first["reason"] is None
    assert first["ring_order"] == 8 and first["scope"] == "interpreted" and first["tau"].startswith("1.0")
    assert first["claim"].startswith("state (pass)")
    assert second["status"] == "invalid" and second["reason"] == "not_proven"


def test_usage_errors_exit_3(capsys):
    for args in ([], ["check"], ["verify", GOOD], ["check", "--source", "nope", GOOD], ["check", "--max-work", "x", GOOD]):
        with pytest.raises(SystemExit) as info:
            main(args)
        assert info.value.code == 3
        capsys.readouterr()
    assert run(capsys, "check", "--source", "circuit=/nonexistent", GOOD)[0] == 3


def test_options(capsys, tmp_path):
    assert run(capsys, "check", "--max-work", "1", GOOD)[0] == 2
    source = tmp_path / "bell.qasm"
    source.write_text("h q[0];")
    code, out, _ = run(capsys, "check", "--source", f"circuit={source}", GOOD)
    assert code == 1 and "source_mismatch" in out


def test_stdin_and_module_entry_point():
    data = (EXAMPLES / "ghz-subset-fail.json").read_bytes()
    done = subprocess.run([sys.executable, "-m", "qucert", "check", "--json", "-"], input=data, capture_output=True)
    assert done.returncode == 0 and json.loads(done.stdout)["status"] == "valid"
    done = subprocess.run([sys.executable, "-m", "qucert", "check", "-"], input=b"\xff{", capture_output=True)
    assert done.returncode == 1 and b"malformed" in done.stdout
    done = subprocess.run([sys.executable, "-m", "qucert", "--version"], capture_output=True)
    assert done.returncode == 0 and done.stdout.strip() == f"qucert {__version__}".encode()


def test_citation_file_has_the_version_of_the_package():
    """CITATION.cff (the metadata of the archived release) names the version of _version.py."""
    import re
    from pathlib import Path

    from qucert import __version__ as version

    path = Path(__file__).resolve().parents[1] / "CITATION.cff"
    if not path.is_file():  # an installed copy of the tests without the repository
        pytest.skip("no CITATION.cff next to the tests")
    text = path.read_text(encoding="utf-8")
    assert re.search(r'^version: "?([^"\n]+)"?$', text, re.M).group(1) == version
    assert re.search(r"^date-released: \d{4}-\d{2}-\d{2}$", text, re.M)
