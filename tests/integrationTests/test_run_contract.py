#!/usr/bin/env python3
"""
Run contract: a HEAT run with a missing input file must exit non-zero and write
results.json with status "failed" and the error message.

Runs nstxuTestCase/batchFile_missingEQ.dat in Docker, with a temporary directory
mounted as the HEAT data directory.

  python3 tests/integrationTests/test_run_contract.py --docker-image plasmapotential/heat:<tag>
  pytest tests/integrationTests/test_run_contract.py -v      (image from HEAT_DOCKER_IMAGE)
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BATCH = "/root/source/HEAT/tests/integrationTests/nstxuTestCase/batchFile_missingEQ.dat"
MANIFEST = "data/nstx_204118_missingEQ/results.json"


def check_missing_eq(docker_image, workspace=REPO_ROOT):
    with tempfile.TemporaryDirectory() as out:
        cmd = ["docker", "run", "--rm",
               "-e", "dockerUID={}".format(os.getuid()),
               "-e", "dockerGID={}".format(os.getgid()),
               "-v", "{}:/root/source/HEAT".format(Path(workspace).resolve()),
               "-v", "{}:/root/HEAT".format(out),
               docker_image, "--m", "t", "--f", BATCH]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        log = proc.stdout + proc.stderr
        assert proc.returncode != 0, "HEAT exited 0 on a missing equilibrium file:\n" + log[-3000:]
        path = Path(out) / MANIFEST
        assert path.is_file(), "no results.json at {}:\n{}".format(MANIFEST, log[-3000:])
        manifest = json.loads(path.read_text())
        assert manifest["status"] == "failed", manifest["status"]
        assert "g204118.DOES_NOT_EXIST" in (manifest["error"] or ""), manifest["error"]
        print("exit code {}; results.json status={!r} error={!r}".format(
            proc.returncode, manifest["status"], manifest["error"]))


def test_missing_eq_fails_cleanly():
    check_missing_eq(os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.3"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--docker-image", default=os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.3"))
    p.add_argument("--workspace", default=str(REPO_ROOT))
    a = p.parse_args()
    check_missing_eq(a.docker_image, a.workspace)
    print("Run contract check passed.")
