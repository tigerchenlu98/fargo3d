#!/usr/bin/env python3
"""Prepare a GO26 pilot run for (re)start, and prune its snapshots.

    restart_prep.py PXX.par            -> prints FRESH, RESTART N or DONE
    restart_prep.py PXX.par --cleanup  -> prunes old snapshots (see KEEP)

Start/restart (run before every launch of fargo3d, e.g. after a
preemption or a wall-time limit):

- The last valid snapshot N is the largest N such that gasdens, gasvx,
  gasvy and gasenergy N all have the full size, and every planetN file
  has a line for output N. A snapshot being written when the job was
  killed is therefore never used.
- No valid snapshot: FRESH. Time series left by an earlier attempt are
  deleted (FARGO3D appends to them).
- N is the final output (Ntot/Ninterm): DONE.
- Otherwise RESTART N. The time series are truncated to the time t_N of
  snapshot N: planet*.dat to output numbers <= N (FARGO3D reads line N
  at the restart and then writes it again: analysis keeps the last of
  duplicate lines), bigplanet*, orbit*, tqwk*, go26diag.dat,
  go26events.dat and go26prof.bin to times <= t_N. Snapshots newer than
  N are deleted (partial, or redone after the restart).

Cleanup (KEEP policy): all four fields are kept for outputs 0, the
checkpoint output (1000 P6, from the manifest or 10), multiples of
FULL_EVERY (all three counts in outputs of Ninterm = 2000; scaled by
2000/Ninterm for runs with finer snapshots), the final output and the two newest valid snapshots; the
density alone for multiples of DENS_EVERY; everything else is deleted.
The *_2d.dat files of the damping setup are never touched.
"""

import argparse
import glob
import json
import os
import re
import struct
import sys

FULL_EVERY = 50     # all fields every 50 outputs (~73.5 kyr)
DENS_EVERY = 10     # density every 10 outputs (~14.7 kyr)
FIELDS = ("gasdens", "gasvx", "gasvy", "gasenergy")
SNAP_RE = re.compile(r"^(gasdens|gasvx|gasvy|gasenergy)(\d+)\.dat$")


def log(msg):
    print("restart_prep: " + msg, file=sys.stderr)


def read_par(path):
    par = {}
    with open(path) as f:
        for line in f:
            s = line.split()
            if s and not s[0].startswith("#") and len(s) >= 2:
                par[s[0].lower()] = s[1]
    return par


def planet_lines(path):
    """Output numbers present in a planetN.dat file, with their times."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for line in f:
            s = line.split()
            if len(s) >= 9:
                try:
                    out.setdefault(int(s[0]), float(s[8]))
                except ValueError:
                    pass
    return out


def snapshots(outdir, nbytes):
    """Output numbers with all four fields at full size."""
    found = {}
    for name in os.listdir(outdir):
        m = SNAP_RE.match(name)
        if m:
            found.setdefault(int(m.group(2)), set())
            if os.path.getsize(os.path.join(outdir, name)) == nbytes:
                found[int(m.group(2))].add(m.group(1))
    return sorted(n for n, f in found.items() if len(f) == 4)


def valid_snapshots(outdir, par, nplanets):
    nx, ny = int(par["nx"]), int(par["ny"])
    nbytes = nx*ny*8
    snaps = snapshots(outdir, nbytes)
    plines = [planet_lines(os.path.join(outdir, f"planet{k}.dat")) for k in range(nplanets)]
    return [n for n in snaps if all(n in p for p in plines)], plines


def count_planets(par, launch):
    cfg = par.get("planetconfig", "NONE")
    path = cfg if os.path.isabs(cfg) else os.path.join(launch, cfg)
    n = 0
    with open(path) as f:
        for line in f:
            if line[:1].isalpha():
                n += 1
    return n


def truncate_text(path, tcol, tmax, comment="#"):
    """Keep comment lines and lines whose column tcol is <= tmax."""
    if not os.path.exists(path):
        return
    keep, dropped = [], 0
    with open(path) as f:
        for line in f:
            if line.startswith(comment) or not line.strip():
                keep.append(line)
                continue
            s = line.split()
            try:
                ok = float(s[tcol]) <= tmax
            except (IndexError, ValueError):
                ok = False          # partial last line
            if ok:
                keep.append(line)
            else:
                dropped += 1
    if dropped:
        tmp = path + ".tmp"
        with open(tmp, "w") as f:
            f.writelines(keep)
        os.replace(tmp, path)
        log(f"{os.path.basename(path)}: dropped {dropped} lines after t = {tmax:.6f}")


def truncate_planet(path, nmax):
    if not os.path.exists(path):
        return
    keep, dropped = [], 0
    with open(path) as f:
        for line in f:
            s = line.split()
            try:
                ok = len(s) >= 9 and int(s[0]) <= nmax
            except ValueError:
                ok = False
            if ok:
                keep.append(line)
            else:
                dropped += 1
    if dropped:
        tmp = path + ".tmp"
        with open(tmp, "w") as f:
            f.writelines(keep)
        os.replace(tmp, path)
        log(f"{os.path.basename(path)}: dropped {dropped} lines after output {nmax}")


def truncate_prof(path, ny, tmax):
    if not os.path.exists(path):
        return
    rec = (3*ny + 2)*8
    size = os.path.getsize(path)
    nrec = size//rec
    keep = 0
    with open(path, "rb") as f:
        for k in range(nrec):
            f.seek(k*rec)
            t = struct.unpack("<d", f.read(8))[0]
            if t <= tmax:
                keep = k + 1
            else:
                break
    if keep*rec != size:
        with open(path, "r+b") as f:
            f.truncate(keep*rec)
        log(f"go26prof.bin: kept {keep} of {size/rec:.2f} records")


def timeseries(outdir):
    pats = ("bigplanet*.dat", "orbit*.dat", "tqwk*.dat", "go26diag.dat", "go26events.dat",
            "go26prof.bin")
    return [p for pat in pats for p in glob.glob(os.path.join(outdir, pat))]


def checkpoint_output(par_path, scale=1):
    run = os.path.splitext(os.path.basename(par_path))[0]
    man = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(par_path))), "manifest.json")
    try:
        with open(man) as f:
            return int(json.load(f)[run]["resolved"]["checkpoint_output"])
    except (OSError, KeyError, ValueError):
        return 10*scale


def ninterm_scale(par):
    """2000/Ninterm: runs with finer snapshots number their outputs that much
    higher; the pruning intervals (in outputs) scale with it."""
    return max(1, 2000//int(par["ninterm"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("par")
    ap.add_argument("--cleanup", action="store_true")
    ap.add_argument("--launch-dir", default=os.getcwd(), help="directory fargo3d runs from")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    par = read_par(args.par)
    outdir = par["outputdir"]
    ninterm, ntot = int(par["ninterm"]), int(par["ntot"])
    dt = float(par["dt"])
    nfinal = ntot//ninterm
    ny = int(par["ny"])
    if not os.path.isdir(outdir) or not glob.glob(os.path.join(outdir, "gasdens*.dat")):
        if args.cleanup:
            return
        for p in timeseries(outdir) if os.path.isdir(outdir) else []:
            if not args.dry_run:
                os.remove(p)
        print("FRESH")
        return
    nplanets = count_planets(par, args.launch_dir)
    valid, plines = valid_snapshots(outdir, par, nplanets)

    if args.cleanup:
        if len(valid) < 3:
            return
        sc = ninterm_scale(par)
        protect = set(valid[-2:]) | {0, nfinal, checkpoint_output(args.par, sc)}
        removed = 0
        for name in os.listdir(outdir):
            m = SNAP_RE.match(name)
            if not m:
                continue
            n = int(m.group(2))
            if n >= valid[-2] or n in protect or n % (FULL_EVERY*sc) == 0:
                continue
            if m.group(1) == "gasdens" and n % (DENS_EVERY*sc) == 0:
                continue
            if not args.dry_run:
                os.remove(os.path.join(outdir, name))
            removed += 1
        if removed:
            log(f"cleanup: removed {removed} snapshot files")
        return

    if not valid:
        log("no valid snapshot: fresh start, removing old time series")
        for p in timeseries(outdir):
            if not args.dry_run:
                os.remove(p)
        print("FRESH")
        return
    n = valid[-1]
    if n >= nfinal:
        print("DONE")
        return
    t_n = plines[0][n]
    tmax = t_n + 0.25*dt
    if not args.dry_run:
        for k in range(nplanets):
            truncate_planet(os.path.join(outdir, f"planet{k}.dat"), n)
            truncate_text(os.path.join(outdir, f"bigplanet{k}.dat"), 8, tmax)
            truncate_text(os.path.join(outdir, f"orbit{k}.dat"), 0, tmax)
            truncate_text(os.path.join(outdir, f"tqwk{k}.dat"), 9, tmax)
        truncate_text(os.path.join(outdir, "go26diag.dat"), 0, tmax)
        truncate_text(os.path.join(outdir, "go26events.dat"), 0, tmax)
        truncate_prof(os.path.join(outdir, "go26prof.bin"), ny, tmax)
        for name in os.listdir(outdir):
            m = SNAP_RE.match(name)
            if m and int(m.group(2)) > n:
                os.remove(os.path.join(outdir, name))
                log(f"removed {name} (after the restart snapshot)")
    log(f"restart from output {n} at t = {t_n:.6f} ({t_n/6.283185307179586:.1f} yr)")
    print(f"RESTART {n}")


if __name__ == "__main__":
    main()
