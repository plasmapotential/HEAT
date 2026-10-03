#surrogateClass.py
#Description:   HEAT interface to the PFCsurrogate fast thermal engine
#Engineer:      T Looby
#Date:          20261003

"""
Class for connecting HEAT heat fluxes to the PFCsurrogate fast thermal engine.

PFCsurrogate (separate repo) contains an exact replica of Elmer FEM's transient heat
solver (same P2 mesh, quadrature, material tables, BDF1 time stepping) that runs on the
GPU (torch + CUDA) or, if those are unavailable, on the CPU (scipy).  It is a drop-in
alternative to the 'elmer' runList option for the heat equation: it reads the same
elmerFile (PFCname, SIF, meshFile) from elmerDir, and the same HF_allSources.csv files.

Enable with the runList option ``thermalSurrogate``.  The PFCsurrogate repo must be
visible inside the container (e.g. bind mount it to /root/source/PFCsurrogate).
"""
import os
import sys
import numpy as np

import toolsClass
tools = toolsClass.tools()

import logging
log = logging.getLogger(__name__)


class ThermalSurrogate:

    def __init__(self, rootDir: str, dataPath: str, chmod=0o774, UID=-1, GID=-1):
        self.rootDir = rootDir
        self.dataPath = dataPath
        self.chmod = chmod
        self.UID = UID
        self.GID = GID
        return

    def setupNumberFormats(self, tsSigFigs=6, shotSigFigs=6):
        self.tsSigFigs = tsSigFigs
        self.tsFmt = "{:." + "{:d}".format(tsSigFigs) + "f}"
        self.shotFmt = "{:0" + "{:d}".format(shotSigFigs) + "d}"
        return

    def allowed_class_vars(self):
        """
        .. Writes a list of recognized class variables to HEAT object
        .. Used for error checking input files and for initialization

        Thermal surrogate variables:
        ----------------------------

        :surrogatePath: path to the PFCsurrogate repository (inside the container).
          Default /root/source/PFCsurrogate.
        :surrogateDt: thermal time step [s].  10 ms reproduces Elmer runs with 10 ms steps.
        :surrogateT0: uniform initial temperature [K].
        :surrogateEngine: auto, gpu or cpu.  auto uses the GPU if torch+CUDA are available.
        :surrogateTstart: start time [s]; default = first HEAT timestep.
        :surrogateTend: end time [s]; default = last HEAT timestep.
        :surrogateHoldLast: if True, the last HEAT heat flux is held until surrogateTend,
          otherwise the flux is zero after the last HEAT timestep (Elmer behaviour).
        """
        self.allowed_vars = [
                             'surrogatePath',
                             'surrogateDt',
                             'surrogateT0',
                             'surrogateEngine',
                             'surrogateTstart',
                             'surrogateTend',
                             'surrogateHoldLast',
                             ]
        return

    def setTypes(self):
        """
        Set variable types / defaults for the input file variables
        """
        defaults = dict(surrogatePath='/root/source/PFCsurrogate', surrogateDt=0.01,
                        surrogateT0=293.15, surrogateEngine='auto', surrogateTstart=None,
                        surrogateTend=None, surrogateHoldLast=False)
        for var, val in defaults.items():
            cur = getattr(self, var, None)
            if cur is None or (isinstance(cur, str) and cur.strip().lower() in ('none', '')):
                setattr(self, var, val)
        for var in ['surrogateDt', 'surrogateT0', 'surrogateTstart', 'surrogateTend']:
            v = getattr(self, var)
            if v is not None:
                setattr(self, var, tools.makeFloat(v))
        if isinstance(self.surrogateHoldLast, str):
            self.surrogateHoldLast = self.surrogateHoldLast.strip().lower() == 'true'
        self.surrogateEngine = str(self.surrogateEngine).strip().lower()
        self.surrogatePath = str(self.surrogatePath).strip()
        return

    def importEngine(self):
        """Import pfcsurrogate.heat_adapter from surrogatePath."""
        if self.surrogatePath not in sys.path:
            sys.path.insert(0, self.surrogatePath)
        try:
            from pfcsurrogate import heat_adapter
        except ImportError as e:
            msg = ("Could not import PFCsurrogate from {} ({}).  Bind mount the repo into the "
                   "container and set surrogatePath.".format(self.surrogatePath, e))
            print(msg)
            log.info(msg)
            raise
        return heat_adapter

    def run(self, PFCs, elmerData, elmerDir, shotPath, timesteps):
        """
        Run the thermal engine for each PFC listed in the elmerFile.

        PFCs: list of HEAT PFC objects; elmerData: dict from FEM.readElmerFile();
        elmerDir: directory holding SIFs and meshes; shotPath: HEAT output path for the
        tag; timesteps: HEAT (MHD) timesteps.
        """
        ha = self.importEngine()
        if elmerDir[-1] != '/':
            elmerDir += '/'
        outRoot = shotPath + 'thermalSurrogate/'
        tools.makeDir(outRoot, clobberFlag=False, mode=self.chmod, UID=self.UID, GID=self.GID)
        ts = np.sort(np.asarray(timesteps, dtype=float))
        results = {}
        for PFC in PFCs:
            if PFC.name not in elmerData:
                print("thermalSurrogate: {} not in elmerFile, skipping".format(PFC.name))
                log.info("thermalSurrogate: {} not in elmerFile, skipping".format(PFC.name))
                continue
            params = elmerData[PFC.name]
            hfTimes, hfFiles = [], []
            for t in ts:
                f = shotPath + self.tsFmt.format(t) + '/' + PFC.name + '/HF_allSources.csv'
                if os.path.isfile(f):
                    hfTimes.append(t)
                    hfFiles.append(f)
            if len(hfFiles) == 0:
                print("thermalSurrogate: no HF_allSources.csv for {}".format(PFC.name))
                log.info("thermalSurrogate: no HF_allSources.csv for {}".format(PFC.name))
                continue
            out = outRoot + PFC.name.replace('.', '_') + '/'
            res = ha.simulate_pfc(unv_file=elmerDir + params['meshFile'],
                                  sif_file=elmerDir + params['SIF'],
                                  hf_times=hfTimes, hf_files=hfFiles, out_dir=out,
                                  dt=self.surrogateDt, T0=self.surrogateT0,
                                  t_start=self.surrogateTstart, t_end=self.surrogateTend,
                                  hold_last=self.surrogateHoldLast,
                                  engine=self.surrogateEngine,
                                  log=lambda m: (print(m), log.info(m)))
            #nodal temperature CSV at each HEAT timestep (same layout as HF CSVs)
            mesh, T, times = res['mesh'], res['T'], res['times']
            xyz = mesh.xyz_m * 1e3
            for t in hfTimes:
                k = int(np.argmin(np.abs(times - t)))
                d = shotPath + self.tsFmt.format(t) + '/' + PFC.name + '/'
                np.savetxt(d + 'T_surrogate.csv', np.column_stack([xyz, T[k]]),
                           delimiter=',', header='X,Y,Z,T[K]')
            results[PFC.name] = {k: v for k, v in res.items() if k not in ('T', 'mesh', 'times')}
        tools.recursivePermissions(outRoot, self.UID, self.GID, self.chmod)
        return results
