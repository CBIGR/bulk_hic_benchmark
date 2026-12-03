"""Run every module on example_data/ (examples/run_example.sh, ~2 min) and check the known answer.

    pytest tests/test_example_pipeline.py        (or: bash examples/run_example.sh)
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_example_pipeline():
    if shutil.which("bash") is None:
        import pytest
        pytest.skip("needs bash")
    env = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env["PATH"]     # same python for `python ...`
    r = subprocess.run(["bash", "examples/run_example.sh"], cwd=ROOT, env=env, capture_output=True, text=True)
    print(r.stdout[-3000:], r.stderr[-3000:])
    assert r.returncode == 0
    assert "ALL CHECKS PASSED" in r.stdout


if __name__ == "__main__":
    test_example_pipeline()
    print("example pipeline: ALL CHECKS PASSED")
