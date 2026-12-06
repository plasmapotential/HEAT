#!/usr/bin/env python3
"""
NSTX-U optical + Elmer: run batchFile_optical_elmer.dat in Docker and check the peak
temperature of each Elmer output frame against reference values.

Elmer exits 0 even when its user library returns no heat flux (a library compiled
against another Elmer build), so the exit code alone does not show that the thermal
solve worked.  The temperatures do.

  python3 tests/integrationTests/verify_nstxu_elmer.py --docker-image plasmapotential/heat:<tag>
  pytest tests/integrationTests/verify_nstxu_elmer.py -v      (image from HEAT_DOCKER_IMAGE)
"""
import argparse
import os
import subprocess
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BATCH = "/root/source/HEAT/tests/integrationTests/nstxuTestCase/batchFile_optical_elmer.dat"
ELMER_DIR = "data/nstx_204118_opticalExampleElmer/elmer"

# Peak temperature [K] of case_t0001..5.vtu.  The gmsh mesh differs slightly from run
# to run, which moves these by a few K; with no heat flux they stay at the IC (300 K).
REFERENCE_TPEAK = [1800.0, 2590.0, 3108.0, 3490.0, 2058.0]
RTOL = 0.02

READ_VTU = r"""
import glob
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy
for f in sorted(glob.glob('/root/HEAT/{}/case_t*.vtu')):
    r = vtkXMLUnstructuredGridReader(); r.SetFileName(f); r.Update()
    print(vtk_to_numpy(r.GetOutput().GetPointData().GetArray('temperature')).max())
""".format(ELMER_DIR)


def check_elmer(docker_image, workspace=REPO_ROOT):
    with tempfile.TemporaryDirectory() as out:
        mounts = ["-v", "{}:/root/source/HEAT".format(Path(workspace).resolve()),
                  "-v", "{}:/root/HEAT".format(out)]
        ids = ["-e", "dockerUID={}".format(os.getuid()), "-e", "dockerGID={}".format(os.getgid())]
        proc = subprocess.run(["docker", "run", "--rm"] + ids + mounts +
                              [docker_image, "--m", "t", "--f", BATCH],
                              capture_output=True, text=True, timeout=3600)
        log = proc.stdout + proc.stderr
        assert proc.returncode == 0, "HEAT exited {}:\n{}".format(proc.returncode, log[-3000:])
        proc = subprocess.run(["docker", "run", "--rm", "--entrypoint", ""] + mounts +
                              [docker_image, "python3", "-c", READ_VTU],
                              capture_output=True, text=True, timeout=600)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        tpeak = [float(x) for x in proc.stdout.split()]
    print("Elmer peak temperature per frame [K]: " + ", ".join("%.1f" % t for t in tpeak))
    assert len(tpeak) == len(REFERENCE_TPEAK), \
        "expected {} Elmer frames, found {}".format(len(REFERENCE_TPEAK), len(tpeak))
    for i, (t, ref) in enumerate(zip(tpeak, REFERENCE_TPEAK), 1):
        assert abs(t - ref) <= RTOL * ref, \
            "frame {}: peak {:.1f} K, expected {:.1f} K within {:.0%}".format(i, t, ref, RTOL)


def test_nstxu_elmer_temperatures():
    check_elmer(os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.6"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--docker-image", default=os.environ.get("HEAT_DOCKER_IMAGE", "plasmapotential/heat:v4.3.6"))
    p.add_argument("--workspace", default=str(REPO_ROOT))
    a = p.parse_args()
    check_elmer(a.docker_image, a.workspace)
    print("Elmer temperature check passed.")
