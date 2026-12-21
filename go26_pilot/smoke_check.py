#!/usr/bin/env python3
"""Checks of the GO26 smoke test (go26_pilot/smoke_test.sh).

    smoke_check.py LOGDIR OUTDIR

LOGDIR holds the smoke test's logs, OUTDIR the FARGO3D outputs (one
directory per run). Prints one PASS/FAIL line per check, then a verdict.

Comparisons are made 1 DT after the start (GPU vs CPU) or after the
restart. There a restarted CPU run differs from the straight one by ~1e-13
in density, ~1e-14 v_K in velocity and ~1e-16 in planet positions (coarse
P06 and P10, measured locally); the tolerances are ~1e4 times larger, and
an error in a kernel or in the restart shows up at 1e-6 or more. Later on
the flow near the planets amplifies round-off: by 10-50 DT two runs that
started 1e-16 apart differ visibly. That drift is printed (INFO), not
tested.
"""

import os
import re
import sys

import numpy as np

LOG, OUT = sys.argv[1], sys.argv[2]
DT_PER_RUN = 1360000      # Ntot of the 1 Myr production runs
MDOT_STEADY = 6.0e-11     # 3 pi alpha h0^2 Sigma0 of disc D2 (code units)
FLOOR = 1.125464448444e-11
NGHY = 3
TOL_RHO = 1e-9            # |d rho|/max(rho, 100 floor), largest cell
TOL_V = 1e-10             # |d v|/v_K, largest cell
TOL_PLANET = 1e-12        # |d r|/r, worst planet
rows = []


def check(ok, name, detail):
    rows.append(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def read(path):
    try:
        with open(path) as f:
            return f.read()
    except OSError:
        return ""


def mesh(d):
    with open(os.path.join(d, "domain_x.dat")) as f:
        nx = len(f.readlines()) - 1
    yf = np.loadtxt(os.path.join(d, "domain_y.dat"))[NGHY:-NGHY]
    return nx, len(yf) - 1, 0.5*(yf[1:] + yf[:-1])


def field(d, name, n):
    nx, ny, _ = mesh(d)
    return np.fromfile(os.path.join(d, f"{name}{n}.dat")).reshape(ny, nx)


def planets(d, n):
    """Planet positions at output n (the last line for n: restarts repeat it)."""
    out = []
    for k in range(3):
        p = np.atleast_2d(np.loadtxt(os.path.join(d, f"planet{k}.dat")))
        out.append(p[p[:, 0] == n][-1, 1:3])
    return np.array(out)


def diag(d):
    return np.loadtxt(os.path.join(d, "go26diag.dat"))


def diffs(da, db, n):
    """Largest differences between two runs at output n: density (relative,
    floored at 100x the density floor), velocities (relative to v_K) and
    planet positions (relative)."""
    _, _, yc = mesh(da)
    vk = yc[:, None]**-0.5
    ra, rb = field(da, "gasdens", n), field(db, "gasdens", n)
    drho = np.max(np.abs(ra - rb)/np.maximum(rb, 100*FLOOR))
    dv = max(np.max(np.abs(field(da, v, n) - field(db, v, n))/vk) for v in ("gasvx", "gasvy"))
    pa, pb = planets(da, n), planets(db, n)
    dp = np.max(np.hypot(*(pa - pb).T)/np.hypot(*pb.T))
    return drho, dv, dp


def fmt(drho, dv, dp):
    return f"density {drho:.1e}, velocities {dv:.1e} v_K, planets {dp:.1e}"


def ok_fields(drho, dv, dp):
    return drho < TOL_RHO and dv < TOL_V and dp < TOL_PLANET


def main():
    env = read(os.path.join(LOG, "env.txt")).splitlines()
    print("\n".join("# " + l for l in env[:3]))

    # 0. Every run finished, with IAS15 from REBOUND.
    for r in ("P06f", "P10f", "P06cg", "P10cg", "P06cc", "P10cc", "P06rs_a", "P06rs_b"):
        t = read(os.path.join(LOG, r + ".log"))
        done = "End of the simulation" in t
        ias = re.search(r"N-body integrator: IAS15 from REBOUND (\S+)", t)
        check(done and ias is not None, f"run {r}",
              ("finished" if done else "DID NOT FINISH") +
              (f", IAS15 from REBOUND {ias.group(1)}" if ias else ", no IAS15 line in the log"))

    # 1. Full-resolution cost on the GPU.
    for r, label in (("P06f", "1 MJ"), ("P10f", "10 MJ")):
        d = os.path.join(OUT, r)
        try:
            t1, t2 = (os.path.getmtime(os.path.join(d, f"gasdens{n}.dat")) for n in (1, 2))
            s_dt = (t2 - t1)/20.0
            rho = field(d, "gasdens", 2)
            ok = bool(np.isfinite(rho).all() and (rho > 0).all())
            check(ok, f"GPU full resolution {r} ({label})",
                  f"{s_dt:.3f} s per DT -> {s_dt*DT_PER_RUN/86400:.1f} days per 1 Myr run"
                  f"{'' if ok else ', NON-FINITE OR NEGATIVE DENSITY'}")
        except Exception as e:
            check(False, f"GPU full resolution {r}", f"error: {e}")

    # 2. GPU against CPU, coarse mesh, 1 DT after the start.
    for r in ("P06", "P10"):
        dg, dc = os.path.join(OUT, r + "cg"), os.path.join(OUT, r + "cc")
        try:
            d1 = diffs(dg, dc, 1)
            gd, cd = diag(dg), diag(dc)
            dm = abs(gd[1, 1]/cd[1, 1] - 1)
            dflux = np.max(np.abs(gd[:2, 2:4] - cd[:2, 2:4]))/MDOT_STEADY
            fg, fc = gd[:2, 4].sum(), cd[:2, 4].sum()
            dfloor = abs(fg - fc)/max(abs(fc), 1e-300)
            ok = (ok_fields(*d1) and dm < 1e-12 and dflux < 1e-6
                  and (dfloor < 1e-3 or max(fg, fc) < 1e-18) and len(gd) == len(cd))
            check(ok, f"GPU vs CPU {r} (coarse, 1 DT)",
                  f"{fmt(*d1)}, disc mass {dm:.1e}, edge fluxes {dflux:.1e} x steady, "
                  f"floor mass {fg:.2e} vs {fc:.2e} Msun")
            rows.append(f"INFO  GPU vs CPU {r} after 10 DT: {fmt(*diffs(dg, dc, 10))}")
        except Exception as e:
            check(False, f"GPU vs CPU {r}", f"error: {e}")

    # 3. Restart on the GPU, 1 DT after the restart.
    state = read(os.path.join(LOG, "gpu_runs.txt"))
    m = re.search(r"restart_prep: (.*)", state)
    da, db = os.path.join(OUT, "P06rs"), os.path.join(OUT, "P06cg")
    try:
        d6 = diffs(da, db, 6)
        ta, tb = diag(da)[:, 0], diag(db)[:, 0]
        series = len(ta) == len(tb) and np.allclose(ta, tb, rtol=0, atol=1e-6) and np.all(np.diff(ta) > 0)
        said = m.group(1).strip() if m else "?"
        ok = said == "RESTART 5" and ok_fields(*d6) and series
        check(ok, "GPU restart (coarse P06, restarted at output 5)",
              f"restart_prep said '{said}'; vs straight run 1 DT later: {fmt(*d6)}; "
              f"go26diag times {'continuous' if series else 'NOT CONTINUOUS'}")
        rows.append(f"INFO  restart vs straight run 5 DT after the restart: {fmt(*diffs(da, db, 10))}")
    except Exception as e:
        check(False, "GPU restart", f"error: {e}")

    # 4. IAS15 known-answer tests.
    txt = read(os.path.join(LOG, "ias15_summary.md"))
    ver = re.search(r"IAS15: REBOUND (\S+) \(git (\w+)\)", txt)
    de, dr, n = 0.0, 0.0, 0
    for line in txt.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 8 and cells[1] == "IAS15":
            n += 1
            de = max(de, float(cells[4]))
            dr = max(dr, float(cells[6]) if cells[6] != "-" else 0.0)
    check(n == 8 and de < 1e-11 and dr < 1e-6, "IAS15 known-answer tests (20000 yr)",
          (f"REBOUND {ver.group(1)} (git {ver.group(2)[:8]}), " if ver else "no summary, ") +
          f"{n} systems, max |dE/E| {de:.1e}, max |r - r_Kepler|/a {dr:.1e}")

    # 5. Job-script plumbing.
    t = read(os.path.join(LOG, "sbatch_test.txt"))
    first = next((l for l in t.splitlines() if "to start at" in l or "rror" in l), t.strip()[:150])
    check("exit=0" in t and "to start at" in t, "resubmission accepted (sbatch --test-only)", first)
    t = " ".join(read(os.path.join(LOG, "scontrol.txt")).split())
    check("PreemptTime=" in t, "PreemptTime readable inside the job", t or "not found")

    print("\n".join(rows))
    nfail = sum(r.startswith("FAIL") for r in rows)
    print("ALL PASS" if nfail == 0 else f"{nfail} FAILED")


if __name__ == "__main__":
    main()
