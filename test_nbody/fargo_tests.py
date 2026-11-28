#!/usr/bin/env python3
"""Tests of the planets' N-body integration inside full FARGO3D runs.

These complement the pure N-body tests of run_tests.sh: here the planets
are integrated by FARGO3D itself, with the gas, so the timestep is the
hydro (CFL) timestep and the planets go through FARGO3D's outputs,
restarts and MPI decomposition. All commands are run from anywhere; run
directories are created under test_nbody/fargo_runs/ (relative paths are
used because FARGO3D's parameter reader truncates long lines).

Commands
--------
  massless [--exe EXE]
      One planet that does not feel the disk (FeelDisk NO, IndirectTerm
      YES). Its orbit must follow the exact Kepler solution, whatever the
      hydro loop does to the timestep (varying CFL timestep, shortened step
      at each output time, outputs). Runs IAS15 and RK5; writes
      figures/fargo_massless.pdf/.png. Pass: IAS15 energy error < 1e-12
      and position error < 1e-8 (the second is limited by FARGO3D's
      running sum of the time, ~1e-10).

  restart [--exe EXE]
      Three Jupiters feeling the disk and each other. A run restarted from
      an intermediate merged output (fargo3d -S) must reproduce the uninterrupted
      run: bit for bit with RK5; to round-off with IAS15, whose internal
      state (predictor, compensated-summation terms) starts afresh on
      restart. Pass: IAS15 relative difference < 1e-10.

  mpi --exe EXE --mpirun "mpirun -np" --nprocs N
      For an MPI build (PARALLEL=1). The same IAS15 run with 1 process and
      with N processes. Without disk forces the planets must be identical;
      with disk forces they agree to round-off (the disk forces are sums
      over the grid, done in a different order). Pass: bitwise, and
      relative difference < 1e-10. Run this on the cluster.

  production --par FILE [--ntot N] [--outdir DIR] [--exe EXE]
      Sets up four copies of a production parameter file: IAS15 and RK5,
      each at the file's CFL number and at half of it. Writes the
      parameter files and a task file (one command per line, e.g. for
      disBatch); add --run to run them here, one after the other.

  production-plot [--outdir DIR]
      Compares the four production runs: semi-major axes and
      eccentricities of the planets, IAS15 vs RK5 (integrator effect)
      against CFL vs CFL/2 (coupling/hydro effect). Writes
      figures/fargo_production.pdf/.png.

--exe defaults to ./fargo3d at the repository root. For IAS15, FARGO3D
must be built with REBOUND_DIR set (see README.md).
"""
import argparse
import math
import os
import shlex
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
RUNS = "test_nbody/fargo_runs"           # relative to REPO
sys.path.insert(0, HERE)
import plot_tests as pt                   # noqa: E402  (style and Kepler solver)
from plot_tests import D                  # noqa: E402

JUPITER = 9.5511e-4

# Small version of the production setup (setups/fargo), fast enough to run
# on a laptop: same disk and planets, coarser grid, smaller domain.
COARSE = {
    "Nx": "128", "Ny": "128", "Xmin": "-3.14159265358979323844", "Xmax": "3.14159265358979323844",
    "Ymin": "0.5", "Ymax": "25.0", "Spacing": "Log",
    "AspectRatio": "0.05", "Sigma0": "5.15e-6", "SigmaSlope": "1.0", "Alpha": "1e-3", "Nu": "0.0",
    "ThicknessSmoothing": "0.6", "RocheSmoothing": "0.0", "Frame": "F", "OmegaFrame": "0.0",
    "IndirectTerm": "YES", "MassTaper": "0.0", "Eccentricity": "0.0",
    "DT": "6.28318", "Ninterm": "1",
}


# --------------------------------------------------------------------------
# Parameter files and runs.
def read_par(path):
    return open(path).read().splitlines()


def make_par(base_lines, overrides):
    """Replace the values of existing keys (case-insensitive), append the others."""
    todo = {k.lower(): (k, v) for k, v in overrides.items()}
    out = []
    for line in base_lines:
        words = line.split()
        if words and not line.lstrip().startswith("#") and words[0].lower() in todo:
            k, v = todo.pop(words[0].lower())
            out.append(f"{k:<20s} {v}")
        else:
            out.append(line)
    out += [f"{k:<20s} {v}" for k, v in todo.values()]
    for line in out:
        if len(line.split("#")[0].rstrip()) > 95:
            sys.exit(f"Parameter line too long for FARGO3D's reader: {line}")
    return "\n".join(out) + "\n"


def setup_run(name, overrides, planets, base=None, rundir=None):
    """Creates RUNS/name with planets.cfg and run.par; returns the par path (relative to REPO)."""
    rundir = rundir or f"{RUNS}/{name}"
    os.makedirs(os.path.join(REPO, rundir), exist_ok=True)
    ov = dict(COARSE) if base is None else {}
    ov.update(overrides)
    if planets is not None:
        cfg = f"{rundir}/planets.cfg"
        with open(os.path.join(REPO, cfg), "w") as f:
            f.write("# Name  Distance  Mass  Accretion  FeelDisk  FeelOthers\n")
            for i, (a, m, feeldisk, feelothers) in enumerate(planets):
                f.write(f"p{i}  {a!r}  {m!r}  0.0  {feeldisk}  {feelothers}\n")
        ov["PlanetConfig"] = cfg
    ov["OutputDir"] = f"{rundir}/out"
    base_lines = base if base is not None else read_par(os.path.join(REPO, "setups/fargo/fargo.par"))
    par = f"{rundir}/run.par"
    with open(os.path.join(REPO, par), "w") as f:
        f.write(make_par(base_lines, ov))
    return par


def run(exe, par, args=(), launcher=None, log="log.txt"):
    rundir = os.path.dirname(par)
    cmd = (launcher or []) + [exe] + list(args) + [par]
    with open(os.path.join(REPO, rundir, log), "w") as f:
        res = subprocess.run(cmd, cwd=REPO, stdout=f, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        sys.exit(f"FAILED ({res.returncode}): {' '.join(cmd)}  -- see {rundir}/{log}")


def planet_rows(par, n, big=True):
    """Rows of (big)planet<n>.dat: TimeStep x y z vx vy vz m t OmegaFrame."""
    out = os.path.join(REPO, os.path.dirname(par), "out")
    fn = os.path.join(out, f"{'big' if big else ''}planet{n}.dat")
    return np.loadtxt(fn, ndmin=2)


def last_rows_by(rows, col):
    """Keeps the last row written for each value of column col (restarts
    rewrite some rows). Use col 0 (output number) for planet*.dat and
    col 8 (time) for bigplanet*.dat, whose column 0 is not a step counter."""
    d = {}
    for r in rows:
        d[r[col]] = r
    return np.array([d[k] for k in sorted(d)])


def orbit_rows(par, n):
    """Initial state (from planet<n>.dat) followed by every DT (bigplanet<n>.dat)."""
    first = planet_rows(par, n, big=False)[:1]
    return np.vstack([first, last_rows_by(planet_rows(par, n), 8)])


def rel_diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-300)))


def verdict(ok):
    return "PASS" if ok else "FAIL"


# --------------------------------------------------------------------------
# Exact Kepler solution for an orbit started at an apsis on the x axis
# (FARGO3D starts planets at apocenter, x = a(1+e), y = 0).
def kepler_errors(rows, m):
    mu = 1 + D(m)
    x0, y0, vx0, vy0 = (D(float(rows[0][k])) for k in (1, 2, 4, 5))
    if y0 != 0 or vx0 != 0 or x0 <= 0 or vy0 <= 0:
        raise ValueError("expected a prograde orbit starting at an apsis on the +x axis")
    a = 1 / (2 / x0 - vy0 * vy0 / mu)
    if x0 <= a:                       # pericenter
        e, sgn, M0 = 1 - x0 / a, 1, D(0)
    else:                             # apocenter
        e, sgn, M0 = x0 / a - 1, -1, pt.PI
    n = (mu / a ** 3).sqrt()
    b = a * (1 - e * e).sqrt()
    E0 = float(D(float(rows[0][4])) ** 2 / 2 + vy0 ** 2 / 2 - mu / x0)
    t_yr, dr, dE = [], [], []
    for r in rows[1:]:
        t = D(float(r[8]))
        s, c = pt._sincos(pt._eccentric_anomaly(M0 + n * t, e))
        xa, ya = sgn * a * (c - e), sgn * b * s
        dr.append(float(((xa - D(float(r[1]))) ** 2 + (ya - D(float(r[2]))) ** 2).sqrt() / a))
        v2 = r[4] ** 2 + r[5] ** 2 + r[6] ** 2
        E = v2 / 2 - float(mu) / math.sqrt(r[1] ** 2 + r[2] ** 2 + r[3] ** 2)
        dE.append(abs((E - E0) / E0))
        t_yr.append(float(t) / pt.YEAR)
    return np.array(t_yr), np.array(dr), np.array(dE)


# --------------------------------------------------------------------------
# Commands.
def cmd_massless(args):
    ntot = args.ntot or 300
    res = {}
    for integ in ("IAS15", "RK5"):
        par = setup_run(f"massless_{integ.lower()}",
                        {"NbodyIntegrator": integ, "Ntot": str(ntot), "Ninterm": str(ntot),
                         "Eccentricity": "0.05"},
                        [(1.0, JUPITER, "NO", "NO")])
        print(f"running {par} ...", flush=True)
        run(args.exe, par)
        res[integ.lower()] = kepler_errors(orbit_rows(par, 0), JUPITER)
    for integ, (t, dr, dE) in res.items():
        print(f"{integ.upper():6s} after {t[-1]:.0f} yr: max |dE/E| = {dE.max():.2e}, "
              f"max |r - r_Kepler|/a = {dr.max():.2e}")
    t, dr, dE = res["ias15"]
    ok = dE.max() < 1e-12 and dr.max() < 1e-8
    print(f"{verdict(ok)}: IAS15 follows the exact Kepler orbit inside FARGO3D")

    fig, axes = pt.plt.subplots(1, 2, figsize=(7.1, 2.6), sharex=True)
    for integ, (t, dr, dE) in res.items():
        pt.loglog_series(axes[0], t, dE, integ)
        pt.loglog_series(axes[1], t, dr, integ)
    axes[0].set_ylabel(r"$|\Delta E / E|$")
    axes[1].set_ylabel(r"$|\mathbf{r} - \mathbf{r}_\mathrm{Kepler}|\,/\,a$")
    axes[0].set_title("Energy", color=pt.TEXT)
    axes[1].set_title("Position", color=pt.TEXT)
    for ax in axes:
        pt.finish_log_axis(ax)
        ax.set_xlabel("Time [yr]")
    pt.layout_with_legend(fig, top=0.86, w_pad=1.5)
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    pt.save(fig, os.path.join(HERE, "figures"), "fargo_massless")
    return ok


PRODUCTION_PLANETS = [(3.0, JUPITER, "YES", "YES"), (5.08726, JUPITER, "YES", "YES"),
                      (8.62674, JUPITER, "YES", "YES")]


def cmd_restart(args):
    ntot, nrestart = 10, 5
    ok_all = True
    for integ in ("RK5", "IAS15"):
        ov = {"NbodyIntegrator": integ, "Ntot": str(ntot), "Ninterm": "1"}
        par_a = setup_run(f"restart_{integ.lower()}_continuous", ov, PRODUCTION_PLANETS)
        par_b = setup_run(f"restart_{integ.lower()}_restarted", dict(ov, Ntot=str(nrestart)), PRODUCTION_PLANETS)
        print(f"running {integ}: continuous, then {nrestart} outputs + restart ...", flush=True)
        run(args.exe, par_a)
        run(args.exe, par_b)
        setup_run(f"restart_{integ.lower()}_restarted", ov, PRODUCTION_PLANETS)  # Ntot back to ntot
        run(args.exe, par_b, args=["-S", str(nrestart)], log="log_restart.txt")
        diffs = []
        for p in range(len(PRODUCTION_PLANETS)):
            ra = last_rows_by(planet_rows(par_a, p, big=False), 0)
            rb = last_rows_by(planet_rows(par_b, p, big=False), 0)
            fa, fb = ra[ra[:, 0] == ntot][0], rb[rb[:, 0] == ntot][0]
            diffs.append(rel_diff(fa[1:7], fb[1:7]))
        d = max(diffs)
        ok = (d == 0.0) if integ == "RK5" else (d < 1e-10)
        ok_all &= ok
        expect = "bitwise" if integ == "RK5" else "< 1e-10"
        print(f"{verdict(ok)}: {integ} restarted vs continuous at output {ntot}: "
              f"max relative difference {d:.2e} (expected {expect})")
    return ok_all


def cmd_mpi(args):
    if not args.mpirun or not args.nprocs:
        sys.exit("mpi needs --mpirun (e.g. \"mpirun -np\" or \"srun -n\") and --nprocs")
    launcher = shlex.split(args.mpirun)
    ok_all = True
    for feeldisk in ("NO", "YES"):
        planets = [(a, m, feeldisk, fo) for a, m, _, fo in PRODUCTION_PLANETS]
        pars = {}
        for n in (1, args.nprocs):
            pars[n] = setup_run(f"mpi_feeldisk{feeldisk.lower()}_np{n}",
                                {"NbodyIntegrator": "IAS15", "Ntot": "10", "Ninterm": "10"}, planets)
            print(f"running FeelDisk {feeldisk} with {n} process(es) ...", flush=True)
            run(args.exe, pars[n], launcher=launcher + [str(n)])
        d = max(rel_diff(planet_rows(pars[1], p)[:, 1:7], planet_rows(pars[args.nprocs], p)[:, 1:7])
                for p in range(len(planets)))
        ok = (d == 0.0) if feeldisk == "NO" else (d < 1e-10)
        ok_all &= ok
        expect = "bitwise" if feeldisk == "NO" else "< 1e-10"
        print(f"{verdict(ok)}: FeelDisk {feeldisk}, 1 vs {args.nprocs} processes: "
              f"max relative difference {d:.2e} (expected {expect})")
    return ok_all


def production_runs(base_lines):
    cfl = 0.44
    for line in base_lines:
        w = line.split()
        if w and w[0].lower() == "cfl":
            cfl = float(w[1])
    return [(integ, c) for integ in ("IAS15", "RK5") for c in (cfl, cfl / 2)]


def cmd_production(args):
    if not args.par:
        sys.exit("production needs --par")
    base = read_par(os.path.abspath(args.par))
    outdir = args.outdir or f"{RUNS}/production"
    tasks = []
    for integ, cfl in production_runs(base):
        name = f"{integ.lower()}_cfl{cfl:g}"
        ov = {"NbodyIntegrator": integ, "CFL": f"{cfl:g}"}
        if args.ntot:
            ov.update(Ntot=str(args.ntot), Ninterm=str(args.ntot))
        par = setup_run(name, ov, None, base=base, rundir=f"{outdir}/{name}")
        tasks.append((par, f"cd {shlex.quote(REPO)} && {args.exe} {par} > {os.path.dirname(par)}/log.txt 2>&1"))
    taskfile = os.path.join(REPO, outdir, "tasks")
    with open(taskfile, "w") as f:
        f.write("\n".join(t for _, t in tasks) + "\n")
    print(f"wrote {len(tasks)} parameter files and {os.path.relpath(taskfile, REPO)}")
    if args.run:
        for par, _ in tasks:
            print(f"running {par} ...", flush=True)
            run(args.exe, par)
    return True


def elements(rows):
    """Heliocentric semi-major axis and eccentricity (G = MSTAR = 1)."""
    r = np.sqrt(rows[:, 1] ** 2 + rows[:, 2] ** 2 + rows[:, 3] ** 2)
    v2 = rows[:, 4] ** 2 + rows[:, 5] ** 2 + rows[:, 6] ** 2
    mu = 1 + rows[:, 7]
    a = 1 / (2 / r - v2 / mu)
    rv = rows[:, 1] * rows[:, 4] + rows[:, 2] * rows[:, 5] + rows[:, 3] * rows[:, 6]
    ex = ((v2 - mu / r) * rows[:, 1] - rv * rows[:, 4]) / mu
    ey = ((v2 - mu / r) * rows[:, 2] - rv * rows[:, 5]) / mu
    ez = ((v2 - mu / r) * rows[:, 3] - rv * rows[:, 6]) / mu
    return a, np.sqrt(ex ** 2 + ey ** 2 + ez ** 2)


def cmd_production_plot(args):
    outdir = args.outdir or f"{RUNS}/production"
    runs = {}
    for d in sorted(os.listdir(os.path.join(REPO, outdir))):
        out = os.path.join(REPO, outdir, d, "out")
        if not os.path.isdir(out):
            continue
        integ, cfl = d.split("_cfl")
        planets = []
        p = 0
        while os.path.exists(os.path.join(out, f"bigplanet{p}.dat")):
            rows = last_rows_by(np.loadtxt(os.path.join(out, f"bigplanet{p}.dat"), ndmin=2), 8)
            planets.append(rows)
            p += 1
        runs[(integ, float(cfl))] = planets
    cfls = sorted({c for _, c in runs}, reverse=True)
    if len(cfls) < 2 or not all((i, c) in runs for i in ("ias15", "rk5") for c in cfls):
        sys.exit(f"need IAS15 and RK5 runs at two CFL numbers in {outdir}")
    hi, lo = cfls[0], cfls[1]

    def common(r1, r2):
        n = min(len(r1[0]), len(r2[0]))
        return [x[:n] for x in r1], [x[:n] for x in r2]

    def max_diff(r1, r2):
        r1, r2 = common(r1, r2)
        da = de = 0
        for p1, p2 in zip(r1, r2):
            a1, e1 = elements(p1)
            a2, e2 = elements(p2)
            da = np.maximum(da, np.abs(a1 - a2) / a1)
            de = np.maximum(de, np.abs(e1 - e2))
        return r1[0][:, 8] / pt.YEAR, da, de

    comparisons = [
        (f"IAS15 vs RK5 (CFL {hi:g})", "#191919", max_diff(runs[("ias15", hi)], runs[("rk5", hi)])),
        (f"CFL {hi:g} vs {lo:g} (IAS15)", "#00b894", max_diff(runs[("ias15", hi)], runs[("ias15", lo)])),
    ]
    fig, axes = pt.plt.subplots(1, 3, figsize=(7.1, 2.5))
    ref = runs[("ias15", hi)]
    for p, rows in enumerate(ref):
        a, _ = elements(rows)
        t = rows[:, 8] / pt.YEAR
        axes[0].plot(t, a, color=pt.TEXT2, lw=1.2)
        axes[0].annotate(f"p{p}", (t[-1], a[-1]), xytext=(3, 0), textcoords="offset points",
                         va="center", fontsize=7, color=pt.TEXT2)
    axes[0].set_title(f"Semi-major axes (IAS15, CFL {hi:g})", color=pt.TEXT)
    axes[0].set_xlabel("Time [yr]")
    axes[0].set_ylabel("$a$ [AU]")
    axes[0].grid(True)
    for label, color, (t, da, de) in comparisons:
        for ax, y in ((axes[1], da), (axes[2], de)):
            keep = (y > 0) & (t > 0)
            ax.loglog(t[keep], y[keep], color=color, label=label)
    axes[1].set_title(r"max over planets of $|\Delta a|/a$", color=pt.TEXT)
    axes[2].set_title(r"max over planets of $|\Delta e|$", color=pt.TEXT)
    for ax in axes[1:]:
        pt.finish_log_axis(ax)
        ax.set_xlabel("Time [yr]")
    handles = [pt.plt.Line2D([], [], color=c, lw=1.4, label=l) for l, c, _ in comparisons]
    fig.tight_layout(rect=(0, 0, 1, 0.86), w_pad=1.0)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    pt.save(fig, os.path.join(HERE, "figures"), "fargo_production")
    for label, _, (t, da, de) in comparisons:
        print(f"{label}: after {t[-1]:.0f} yr, max |da|/a = {da[-1]:.2e}, max |de| = {de[-1]:.2e}")
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["massless", "restart", "mpi", "production", "production-plot"])
    ap.add_argument("--exe", default="./fargo3d", help="FARGO3D executable (relative to the repo root or absolute)")
    ap.add_argument("--mpirun", help='MPI launcher without the process count, e.g. "mpirun -np"')
    ap.add_argument("--nprocs", type=int, help="number of MPI processes for the mpi test")
    ap.add_argument("--par", help="production parameter file (production)")
    ap.add_argument("--ntot", type=int, help="number of DT to run (massless, production)")
    ap.add_argument("--outdir", help="directory of the production runs, relative to the repo root")
    ap.add_argument("--run", action="store_true", help="production: run the four runs here")
    args = ap.parse_args()
    if args.command != "production-plot" and not os.path.exists(os.path.join(REPO, args.exe)):
        sys.exit(f"FARGO3D executable not found: {args.exe}")
    ok = {"massless": cmd_massless, "restart": cmd_restart, "mpi": cmd_mpi,
          "production": cmd_production, "production-plot": cmd_production_plot}[args.command](args)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
