#!/usr/bin/env python3
"""Renumber a run's snapshots after its Ninterm is divided by FACTOR.

    renumber_outputs.py OUTPUTDIR FACTOR

Used once, with the run's job stopped, when a run moves to finer snapshots
(make_runs.py FINE_RUNS): output k written with the old Ninterm is output
FACTOR*k with the new one. Renames gasdens/gasvx/gasvy/gasenergy/summary
files k -> FACTOR*k and multiplies the output number (column 0) of
planet*.dat. The time series indexed by time (bigplanet, orbit, tqwk,
go26diag, go26events, go26prof) need no change. Files *_2d.dat belong to
output 0 and are not touched. A marker file stops a second application.
"""

import glob
import os
import re
import sys

SNAP_RE = re.compile(r"^(gasdens|gasvx|gasvy|gasenergy|summary)(\d+)\.dat$")


def main():
    outdir, factor = sys.argv[1], int(sys.argv[2])
    marker = os.path.join(outdir, f"renumbered_x{factor}")
    if os.path.exists(marker):
        sys.exit(f"renumber_outputs: {outdir} already renumbered ({marker})")
    if os.path.exists(os.path.join(outdir, "go26.lock")):
        print("renumber_outputs: note: go26.lock exists; make sure no job is running this run")

    snaps = []
    for name in os.listdir(outdir):
        m = SNAP_RE.match(name)
        if m:
            snaps.append((int(m.group(2)), m.group(1), name))
    for k, kind, name in sorted(snaps, reverse=True):      # largest first: no clobbering
        if k == 0:
            continue
        new = os.path.join(outdir, f"{kind}{factor*k}.dat")
        if os.path.exists(new):
            sys.exit(f"renumber_outputs: {new} exists, stopping")
        os.rename(os.path.join(outdir, name), new)

    for p in sorted(glob.glob(os.path.join(outdir, "planet*.dat"))):
        with open(p) as f:
            lines = f.readlines()
        out = []
        for line in lines:
            cols = line.split("\t", 1)
            out.append(f"{factor*int(cols[0])}\t{cols[1]}" if len(cols) == 2 and cols[0].strip().isdigit() else line)
        with open(p + ".tmp", "w") as f:
            f.writelines(out)
        os.replace(p + ".tmp", p)

    with open(marker, "w") as f:
        f.write(f"outputs renumbered k -> {factor}*k\n")
    print(f"renumber_outputs: {outdir}: {len(snaps)} snapshot files, planet files x{factor}")


if __name__ == "__main__":
    main()
