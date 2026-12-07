#surrogateClass.py
#Description:   HEAT interface to the HEATthermal fast thermal engine
#Engineer:      T Looby
#Date:          20261003

"""
Class for connecting HEAT heat fluxes to an external transient thermal solver,
HEATthermal (Python package ``pfcsurrogate``, not part of HEAT).

An alternative to the 'elmer' runList option for the heat equation: it reads the same
elmerFile (PFCname, SIF, meshFile) from elmerDir and the same HF_allSources.csv files,
and calls ``pfcsurrogate.run_tile`` once per PFC with SI arrays.

Enable with the runList option ``thermalSurrogate``.  The package must be installed in
the image, or ``surrogatePath`` must point to a source checkout.  Without it, a run that
asks for ``thermalSurrogate`` stops with an error before the heat flux calculation; runs
that do not ask for it never import it.
"""
import os
import sys
import json
import time
import numpy as np

import toolsClass
tools = toolsClass.tools()

import logging
log = logging.getLogger(__name__)

#oldest HEATthermal interface (pfcsurrogate.API_VERSION) this adapter works with
MIN_API_VERSION = 1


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

        :surrogatePath: optional path to a HEATthermal source checkout (inside the
          container), used instead of the installed package.  Default None.
        :surrogateDt: thermal time step [s].  10 ms reproduces Elmer runs with 10 ms steps.
        :surrogateT0: uniform initial temperature [K].
        :surrogateEngine: auto, gpu or cpu.  auto uses the GPU if torch+CUDA are available.
        :surrogateTstart: start time [s]; default = first HEAT timestep.
        :surrogateTend: end time [s]; default = last HEAT timestep.
        :surrogateHoldLast: if True, the last HEAT heat flux is held until surrogateTend,
          otherwise the flux is zero after the last HEAT timestep (Elmer behaviour).
        :surrogateMaxSubstep: largest GPU substep [s], passed to run_tile as max_substep.
          Default None leaves the HEATthermal default (10 ms substeps); a value >= surrogateDt
          gives GPU steps of exactly surrogateDt, as Elmer takes.  Needs a HEATthermal
          that accepts max_substep.
        """
        self.allowed_vars = [
                             'surrogatePath',
                             'surrogateDt',
                             'surrogateT0',
                             'surrogateEngine',
                             'surrogateTstart',
                             'surrogateTend',
                             'surrogateHoldLast',
                             'surrogateMaxSubstep',
                             ]
        return

    def setTypes(self):
        """
        Set variable types / defaults for the input file variables
        """
        defaults = dict(surrogatePath=None, surrogateDt=0.01,
                        surrogateT0=293.15, surrogateEngine='auto', surrogateTstart=None,
                        surrogateTend=None, surrogateHoldLast=False, surrogateMaxSubstep=None)
        for var, val in defaults.items():
            cur = getattr(self, var, None)
            if cur is None or (isinstance(cur, str) and cur.strip().lower() in ('none', '')):
                setattr(self, var, val)
        for var in ['surrogateDt', 'surrogateT0', 'surrogateTstart', 'surrogateTend',
                    'surrogateMaxSubstep']:
            v = getattr(self, var)
            if v is not None:
                setattr(self, var, tools.makeFloat(v))
        if isinstance(self.surrogateHoldLast, str):
            self.surrogateHoldLast = self.surrogateHoldLast.strip().lower() == 'true'
        self.surrogateEngine = str(self.surrogateEngine).strip().lower()
        if self.surrogatePath is not None:
            self.surrogatePath = str(self.surrogatePath).strip()
        return

    def importEngine(self):
        """
        Imports the HEATthermal package (Python name pfcsurrogate) and checks its
        API_VERSION.  surrogatePath, if it is an existing directory, is put first on
        sys.path (development override for a source checkout); otherwise the installed
        package is used.  Raises with a clear message if the package is absent or too old.
        """
        p = self.surrogatePath
        if p is not None and os.path.isdir(p) and p not in sys.path:
            sys.path.insert(0, p)
        try:
            import pfcsurrogate
        except ImportError as e:
            msg = ("thermalSurrogate needs the HEATthermal package (Python name pfcsurrogate), "
                   "which is not installed in this image ({}).  Use an image that includes it, "
                   "or set surrogatePath to a HEATthermal source checkout.".format(e))
            print(msg)
            log.error(msg)
            raise ImportError(msg) from e
        api = getattr(pfcsurrogate, 'API_VERSION', 0)
        if api < MIN_API_VERSION:
            msg = ("thermalSurrogate needs HEATthermal API_VERSION >= {}, found {} at {}.  "
                   "Update HEATthermal.".format(MIN_API_VERSION, api,
                                                 getattr(pfcsurrogate, '__file__', '?')))
            print(msg)
            log.error(msg)
            raise ImportError(msg)
        return pfcsurrogate

    @staticmethod
    def readHFcsv(path):
        """
        HEAT point-cloud CSV (header line, then X, Y, Z [mm], q [MW/m^2]) ->
        (xyz [m], q [W/m^2]).  NaN / inf heat flux is treated as 0.
        """
        d = np.genfromtxt(path, delimiter=',', skip_header=1)
        d = d.reshape(-1, 4)
        q = np.nan_to_num(d[:, 3], nan=0.0, posinf=0.0, neginf=0.0) * 1e6
        return d[:, :3] * 1e-3, q

    @staticmethod
    def writeVTU(path, xyz_m, cells, point_data, time_value=None):
        """
        Minimal ASCII VTU writer for P2 tets (VTK_QUADRATIC_TETRA, same node order as
        Elmer 510).  Coordinates in mm (HEAT convention).
        """
        pts = np.asarray(xyz_m) * 1e3
        nc, nn = cells.shape
        ctype = 24 if nn == 10 else 10
        with open(path, 'w') as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="0.1">\n'
                    '<UnstructuredGrid>\n')
            if time_value is not None:
                f.write('<FieldData><DataArray type="Float64" Name="TimeValue" '
                        'NumberOfTuples="1">%.9g</DataArray></FieldData>\n' % time_value)
            f.write('<Piece NumberOfPoints="%d" NumberOfCells="%d">\n' % (len(pts), nc))
            f.write('<PointData>\n')
            for name, v in point_data.items():
                f.write('<DataArray type="Float64" Name="%s" format="ascii">\n' % name)
                np.savetxt(f, np.asarray(v).reshape(1, -1), fmt='%.6g')
                f.write('</DataArray>\n')
            f.write('</PointData>\n<Points><DataArray type="Float64" NumberOfComponents="3" '
                    'format="ascii">\n')
            np.savetxt(f, pts, fmt='%.9g')
            f.write('</DataArray></Points>\n<Cells>\n<DataArray type="Int64" Name="connectivity" '
                    'format="ascii">\n')
            np.savetxt(f, cells, fmt='%d')
            f.write('</DataArray>\n<DataArray type="Int64" Name="offsets" format="ascii">\n')
            np.savetxt(f, (np.arange(nc) + 1) * nn, fmt='%d')
            f.write('</DataArray>\n<DataArray type="UInt8" Name="types" format="ascii">\n')
            np.savetxt(f, np.full(nc, ctype), fmt='%d')
            f.write('</DataArray>\n</Cells>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n')

    def run(self, PFCs, elmerData, elmerDir, shotPath, timesteps):
        """
        Run the thermal engine for each PFC listed in the elmerFile.

        PFCs: list of HEAT PFC objects; elmerData: dict from FEM.readElmerFile();
        elmerDir: directory holding SIFs and meshes; shotPath: HEAT output path for the
        tag; timesteps: HEAT (MHD) timesteps.

        Time convention (same as HEAT -> Elmer): the run starts at surrogateTstart
        (default: first HEAT timestep) with uniform surrogateT0 and ends at
        surrogateTend (default: last HEAT timestep).  The flux of step k is evaluated
        at t_(k+1), linearly interpolated between HEAT timesteps, and is zero after the
        last HEAT timestep unless surrogateHoldLast.

        Outputs per PFC in <shotPath>/thermalSurrogate/<PFC>/: T_history.h5 (all
        steps), Tmax.csv, T_<t>.vtu at each HEAT timestep and at the end,
        summary.json; and <shotPath>/<t>/<PFC>/T_surrogate.csv at each HEAT timestep.
        """
        ts_engine = self.importEngine()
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

            tW = time.time()
            xyz, Q = None, []
            for f in hfFiles:
                xyz_f, q = self.readHFcsv(f)
                if xyz is None:
                    xyz = xyz_f
                elif not np.array_equal(xyz, xyz_f):
                    raise ValueError("thermalSurrogate: heat flux points of {} differ between "
                                     "timesteps ({})".format(PFC.name, f))
                Q.append(q)
            hfTimes = np.asarray(hfTimes)
            tStart = hfTimes.min() if self.surrogateTstart is None else self.surrogateTstart
            tEnd = hfTimes.max() if self.surrogateTend is None else self.surrogateTend
            n = max(1, int(round((tEnd - tStart) / self.surrogateDt)))
            tFinal = tStart + self.surrogateDt * n

            out = outRoot + PFC.name.replace('.', '_') + '/'
            os.makedirs(out, exist_ok=True)
            #max_substep only when set, so older HEATthermal versions keep working
            extra = {}
            if self.surrogateMaxSubstep is not None:
                extra['max_substep'] = self.surrogateMaxSubstep
            res = ts_engine.run_tile(elmerDir + params['meshFile'], elmerDir + params['SIF'],
                                     hfTimes, xyz, np.asarray(Q),
                                     self.surrogateDt, tStart, tEnd, self.surrogateT0,
                                     hold_last=self.surrogateHoldLast,
                                     engine=self.surrogateEngine,
                                     return_times=list(hfTimes) + [tFinal],
                                     cache_dir=out + 'mesh',
                                     history_file=out + 'T_history.h5',
                                     **extra)
            msg = ('thermalSurrogate: %s engine, %d nodes, %d steps of %.4g s (t=%.4g..%.4g)'
                   % (res.engine, len(res.nodes_xyz), res.timings['n_steps'], self.surrogateDt,
                      res.step_times[0], res.step_times[-1]))
            print(msg)
            log.info(msg)

            #outputs in HEAT's layout
            np.savetxt(out + 'Tmax.csv',
                       np.column_stack([res.step_times, res.Tmax_surface, res.Tmax_volume]),
                       delimiter=',', header='t[s], Tmax_surface[K], Tmax_volume[K]', comments='# ')
            written = []
            for tw in list(hfTimes) + [tFinal]:
                k = int(np.argmin(np.abs(res.times - tw)))
                name = 'T_%.6f.vtu' % res.times[k]
                if name not in written:
                    self.writeVTU(out + name, res.nodes_xyz, res.cells, {'T': res.T[k]}, res.times[k])
                    written.append(name)
            xyz_mm = res.nodes_xyz * 1e3
            for t in hfTimes:
                k = int(np.argmin(np.abs(res.times - t)))
                d = shotPath + self.tsFmt.format(t) + '/' + PFC.name + '/'
                np.savetxt(d + 'T_surrogate.csv', np.column_stack([xyz_mm, res.T[k]]),
                           delimiter=',', header='X,Y,Z,T[K]')
            summary = dict(engine=res.engine, n_steps=res.timings['n_steps'], dt=self.surrogateDt,
                           Tmax=float(res.Tmax_volume.max()), sim_s=res.timings['solve_s'],
                           ms_per_step=res.timings['ms_per_step'], wall_s=time.time() - tW,
                           vtu=written, out_dir=out, timings=res.timings)
            with open(out + 'summary.json', 'w') as fh:
                json.dump(summary, fh, indent=1)
            msg = 'thermalSurrogate: Tmax %.1f K, %.2f ms/step (%s)' % (
                summary['Tmax'], summary['ms_per_step'], res.engine)
            print(msg)
            log.info(msg)
            results[PFC.name] = summary
        tools.recursivePermissions(outRoot, self.UID, self.GID, self.chmod)
        return results
