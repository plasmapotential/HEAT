#!/usr/bin/env python3
"""
thermalSurrogate fails cleanly when its package (pfcsurrogate) is not installed: HEAT
exits non-zero with a message naming the package, before the heat flux calculation.

  python3 tests/integrationTests/test_thermal_surrogate_absent.py --docker-image plasmapotential/heat:<tag>
  pytest tests/integrationTests/test_thermal_surrogate_absent.py -v   (image from HEAT_DOCKER_IMAGE)
"""
import argparse
import os
import subprocess
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BATCH = "/root/source/HEAT/tests/integrationTests/nstxuTestCase/batchFile_thermalSurrogate_absent.dat"


def check_absent(docker_image, workspace=REPO_ROOT):
    with tempfile.TemporaryDirectory() as out:
        cmd = ["docker", "run", "--rm",
               "-e", "dockerUID={}".format(os.getuid()),
               "-e", "dockerGID={}".format(os.getgid()),
               "-v", "{}:/root/source/HEAT".format(Path(workspace).resolve()),
               "-v", "{}:/root/HEAT".format(out),
               docker_image, "--m", "t", "--f", BATCH]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    log = proc.stdout + proc.stderr
    assert proc.returncode != 0, "HEAT exited 0 without the thermal package:\n" + log[-3000:]
    assert "pfcsurrogate" in log, "error does not name the package:\n" + log[-3000:]
    assert "Maximum optical heat load" not in log, "failed only after the heat flux calculation"
    print("exit code {}; failed before the heat flux calculation".format(proc.returncode))


def test_thermal_surrogate_absent_fails_cleanly():
    check_absent(os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.3"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--docker-image", default=os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.3"))
    p.add_argument("--workspace", default=str(REPO_ROOT))
    a = p.parse_args()
    check_absent(a.docker_image, a.workspace)
    print("thermalSurrogate absent-package check passed.")
