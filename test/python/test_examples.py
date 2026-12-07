"""
Run the Python examples: every examples/<track>/<name>/main.py, which checks
its own result and exits with a nonzero status if the check fails, and the
older scripts of examples/python-api-example.

An example whose optional dependencies are missing
is skipped. Set PCMS_REQUIRE_EXAMPLES=1 to require
those examples to run.
"""

import os
import pathlib
import subprocess
import sys

import pytest
import pcms
try:
    import PyOmega_h as omega_h
except ImportError:  # pcms built without Omega_h
    omega_h = None

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
EXAMPLES_DIR = REPO_ROOT / "examples" / "python-api-example"
EXAMPLE_TIMEOUT_SECONDS = 600

# examples/<track>/<name>/main.py, and the features of pcms each one needs
EXAMPLES = sorted(
    p.parent.relative_to(REPO_ROOT / "examples").as_posix()
    for p in (REPO_ROOT / "examples").glob("*/*/main.py"))
REQUIRES = {"fields/mesh-fields": ["omega_h"]}


def _test_data_dir():
    return pathlib.Path(
        os.environ.get("PCMS_TEST_DATA_DIR", REPO_ROOT / "pcms_testcases")
    )


def _skip_or_fail(reason):
    if os.environ.get("PCMS_REQUIRE_EXAMPLES", "0") == "1":
        pytest.fail(f"{reason} (PCMS_REQUIRE_EXAMPLES=1)")
    pytest.skip(reason)


def _run_example(script, *args):
    result = subprocess.run(
        [sys.executable, str(script), *map(str, args)],
        capture_output=True,
        text=True,
        timeout=EXAMPLE_TIMEOUT_SECONDS,
    )
    assert result.returncode == 0, (
        f"{script} exited with {result.returncode}\n"
        f"--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}"
    )
    return result.stdout


@pytest.mark.parametrize("example", EXAMPLES)
def test_example(example):
    for feature in REQUIRES.get(example, []):
        if not pcms.features[feature]:
            _skip_or_fail(f"pcms was built without {feature}")
    if "omega_h" in REQUIRES.get(example, []) and omega_h is None:
        _skip_or_fail("PyOmega_h is not available")
    _run_example(REPO_ROOT / "examples" / example / "main.py")


def test_conservative_transfer_example():
    if not hasattr(pcms, "create_intersection_quadrature"):
        _skip_or_fail("pcms was built without OMEGA_H")
    stdout = _run_example(EXAMPLES_DIR / "example_conservative_transfer.py")
    assert "Field transfer completed" in stdout


def test_flow_example():
    if not hasattr(omega_h, "exodus_open"):
        _skip_or_fail("PyOmega_h was built without Exodus support")
    exo_path = _test_data_dir() / "exodus" / "flow" / "flow.exo"
    if not exo_path.exists():
        _skip_or_fail(f"test data not found: {exo_path}")
    with open(exo_path, "rb") as f:
        if f.read(64).startswith(b"version https://git-lfs"):
            _skip_or_fail(f"{exo_path} is a Git LFS pointer; fetch it with "
                          "git lfs pull")
    stdout = _run_example(EXAMPLES_DIR / "flow_example.py", exo_path)
    assert "SUCCESS" in stdout

