#!/usr/bin/env python3
"""Initial-condition figures of the GO26 pilot, from FARGO3D's own t = 0
outputs (gasdens0.dat, gasvx0.dat, ic_profiles.dat, planet*.dat).

    python3 go26_pilot/plot_ic.py ROOT OUTDIR

ROOT holds one output directory per run (P01 ... P20). Writes
ic_sigma.png, ic_gaps.png, ic_maps.png, ic_velocity.png to OUTDIR and
prints a cross-check of the FARGO3D profiles against go26_ic.py.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import go26_ic  # noqa: E402

NGHY = 3
FLOOR = 1.0e-4*go26_ic.AU_CM**2/go26_ic.MSUN_G     # 1e-4 g/cm^2, as in make_runs.py
# Categorical palette, fixed order (validated): 1, 2, 3, 5, 10 MJ
MASS_COLORS = {1: "#257de0", 2: "#f47230", 3: "#00b894", 5: "#f2a600", 10: "#ee7fac"}
PLANET_COLORS = ["#257de0", "#f47230", "#00b894"]
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
DISKS = {"D1": "D1: 0.005 Msun, α = 1e-3", "D2": "D2: 0.015 Msun, α = 1e-3",
         "D3": "D3: 0.045 Msun, α = 1e-3", "D4": "D4: 0.015 Msun, α = 1e-4"}

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 1.6,
                     "legend.frameon": False, "figure.dpi": 130})


def load(rundir):
    yf = np.loadtxt(os.path.join(rundir, "domain_y.dat"))[NGHY:-NGHY]
    xf = np.loadtxt(os.path.join(rundir, "domain_x.dat"))
    nx, ny = len(xf) - 1, len(yf) - 1
    rho = np.fromfile(os.path.join(rundir, "gasdens0.dat")).reshape(ny, nx)
    vx_path = os.path.join(rundir, "gasvx0.dat")
    vx = np.fromfile(vx_path).reshape(ny, nx) if os.path.exists(vx_path) else None
    prof = np.loadtxt(os.path.join(rundir, "ic_profiles.dat"))
    planets = [np.loadtxt(os.path.join(rundir, f"planet{k}.dat"), ndmin=2)[0] for k in range(3)]
    return dict(nx=nx, ny=ny, yf=yf, xf=xf, rc=0.5*(yf[1:] + yf[:-1]), rho=rho, vx=vx,
                prof=prof, planets=planets)


def shade_zones(ax):
    y_inf, y_sup = go26_ic.damping_limits()
    for a, b in ((1.0, y_inf), (y_sup, 75.0)):
        ax.axvspan(a, b, color="#d9d9d9", alpha=0.6, lw=0)


def fig_sigma(data, runs, out):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    for ax, disk in zip(axes.flat, DISKS):
        shade_zones(ax)
        sel = [r for r in runs if r["disk_id"] == disk]
        r0 = data[sel[0]["run_id"]]
        ax.loglog(r0["rc"], r0["prof"][:, 1], color=INK2, ls="--", lw=1.0, label="smooth Σ_bg")
        for run in sel:
            d = data[run["run_id"]]
            m = int(run["mp1_mj"])
            ax.loglog(d["rc"], d["rho"].mean(axis=1), color=MASS_COLORS[m],
                      label=f"{m} MJ ({run['run_id']})")
        ax.axhline(go26_ic.SIGMA_FLOOR, color=INK2, ls=":", lw=1.0)
        ax.text(1.05, go26_ic.SIGMA_FLOOR*1.6, "floor 1e-4 g/cm²", color=INK2, fontsize=7.5)
        for a in (6.0, 11.5, 23.0):
            ax.axvline(a, color=INK2, lw=0.6, alpha=0.6)
        ax.set_title(DISKS[disk], color=INK, fontsize=9.5, loc="left")
        ax.set_xlim(1, 75)
        ax.set_ylim(3e-13, 3e-4)
    for ax in axes[1]:
        ax.set_xlabel("R (au)")
    for ax in axes[:, 0]:
        ax.set_ylabel("initial Σ (Msun/au²), ring mean")
    axes[0, 0].legend(loc="lower left", fontsize=7.5)
    fig.suptitle("GO26 pilot, t = 0: Duffell (2020) gaps, min overlap rule. Gray bands: damping zones; "
                 "thin lines: planets at 6, 11.5, 23 au", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "ic_sigma.png"))
    plt.close(fig)


def fig_gaps(data, out):
    cases = [("P06", "D2, 1 MJ, α = 1e-3"), ("P10", "D2, 10 MJ, α = 1e-3"),
             ("P16", "D4, 1 MJ, α = 1e-4"), ("P20", "D4, 10 MJ, α = 1e-4")]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    for ax, (run, title) in zip(axes.flat, cases):
        p = data[run]["prof"]
        r = p[:, 0]
        shade_zones(ax)
        for k in range(3):
            ax.loglog(r, p[:, 2 + k], color=PLANET_COLORS[k], lw=1.2,
                      label=f"f{k+1} (planet at {(6, 11.5, 23)[k]} au)")
        ax.loglog(r, p[:, 5]/p[:, 1], color=INK, lw=1.0, ls="--", label="Σ_init/Σ_bg (min, floored)")
        ax.set_title(f"{run}: {title}", color=INK, fontsize=9.5, loc="left")
        ax.set_xlim(1, 75)
        ax.set_ylim(1e-9, 2)
    for ax in axes[1]:
        ax.set_xlabel("R (au)")
    for ax in axes[:, 0]:
        ax.set_ylabel("depletion factor")
    axes[0, 0].legend(loc="lower left", fontsize=7.5)
    fig.suptitle("Duffell (2020) depletion factor of each planet (colors) and the initial profile "
                 "Σ_init/Σ_bg = max(min_i f_i, floor/Σ_bg) (dashed; its sloped flat parts are the "
                 "density floor)", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "ic_gaps.png"))
    plt.close(fig)


def fig_maps(data, out, rmax=32.0):
    cases = [("P06", "D2, 1 MJ, α = 1e-3"), ("P10", "D2, 10 MJ, α = 1e-3"),
             ("P16", "D4, 1 MJ, α = 1e-4"), ("P20", "D4, 10 MJ, α = 1e-4")]
    norm = LogNorm(vmin=1e-11, vmax=2e-5)
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 9.0))
    for ax, (run, title) in zip(axes.flat, cases):
        d = data[run]
        jmax = np.searchsorted(d["yf"], rmax)
        R, P = np.meshgrid(d["yf"][:jmax + 1], d["xf"], indexing="ij")
        im = ax.pcolormesh(R*np.cos(P), R*np.sin(P), d["rho"][:jmax], norm=norm, cmap="inferno",
                           shading="flat", rasterized=True)
        for k, pl in enumerate(d["planets"]):
            ax.plot(pl[1], pl[2], "o", ms=7, mfc="none", mec="white", mew=1.4)
            ax.annotate(f"{k+1}", (pl[1], pl[2]), xytext=(6, 6), textcoords="offset points",
                        color="white", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlim(-rmax, rmax)
        ax.set_ylim(-rmax, rmax)
        ax.set_title(f"{run}: {title}", color=INK, fontsize=9.5, loc="left")
        ax.set_xlabel("x (au)")
        ax.set_ylabel("y (au)")
        ax.grid(False)
    cb = fig.colorbar(im, ax=axes, shrink=0.85, pad=0.02)
    cb.set_label("Σ at t = 0 (Msun/au²), log scale; floor = 1.1e-11")
    fig.suptitle("Initial surface density (inner 32 au of the 1-75 au mesh), planets circled",
                 fontsize=9.5, color=INK)
    fig.savefig(os.path.join(out, "ic_maps.png"))
    plt.close(fig)


def fig_velocity(data, out):
    cases = [("P06", 1, "-", "1 MJ, α = 1e-3 (P06)"), ("P16", 1, "--", "1 MJ, α = 1e-4 (P16)"),
             ("P10", 10, "-", "10 MJ, α = 1e-3 (P10)"), ("P20", 10, "--", "10 MJ, α = 1e-4 (P20)")]
    fig, axes = plt.subplots(2, 1, figsize=(9.5, 7.5), sharex=True)
    for run, m, ls, label in cases:
        d = data[run]
        if d["vx"] is None:
            continue
        r = d["rc"]
        vphi = d["vx"].mean(axis=1)
        vk = 1.0/np.sqrt(r)
        axes[0].semilogx(r, vphi/vk - 1, color=MASS_COLORS[m], ls=ls, lw=1.2, label=label)
        k2 = np.gradient((r*vphi)**2, r)/r**3/(1.0/r**3)
        axes[1].semilogx(r, k2, color=MASS_COLORS[m], ls=ls, lw=1.0, label=label)
        neg = k2 < 0
        axes[1].plot(r[neg], k2[neg], "o", ms=3, color=MASS_COLORS[m], mec="white", mew=0.5)
    for ax in axes:
        shade_zones(ax)
        for a in (6.0, 11.5, 23.0):
            ax.axvline(a, color=INK2, lw=0.6, alpha=0.6)
        ax.set_xlim(1, 75)
    axes[0].set_ylabel("v_φ / v_K − 1")
    axes[0].set_ylim(-0.03, 0.03)
    axes[0].legend(fontsize=7.5, loc="upper right", ncol=2)
    axes[0].set_title("Initial rotation: pressure support of the gapped gas plus the planets' "
                      "axisymmetric gravity", color=INK, fontsize=9.5, loc="left")
    axes[1].axhline(0, color=INK, lw=0.8)
    axes[1].set_ylim(-3, 4)
    axes[1].set_ylabel("κ² / Ω_K²")
    axes[1].set_xlabel("R (au)")
    axes[1].set_title("Epicyclic frequency; dots: Rayleigh-unstable cells (κ² < 0)", color=INK,
                      fontsize=9.5, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "ic_velocity.png"))
    plt.close(fig)


def crosscheck(data, runs):
    print("run  M_init (Msun)   max|Σ_FARGO/Σ_py - 1|   floored cells   κ²<0 cells (min κ²/Ω²)")
    for run in runs:
        d = data[run["run_id"]]
        sig_c = d["rho"].mean(axis=1)
        sig_py = go26_ic.sigma_init(d["rc"], run, floor=FLOOR)
        rel = np.max(np.abs(sig_c/sig_py - 1))
        mass = np.sum(sig_c*np.pi*(d["yf"][1:]**2 - d["yf"][:-1]**2))
        nfl = int(np.sum(sig_c <= FLOOR*1.0001))
        kneg, kmin = "-", ""
        if d["vx"] is not None:
            r = d["rc"]
            vphi = d["vx"].mean(axis=1)
            k2 = np.gradient((r*vphi)**2, r)
            kneg = int(np.sum(k2 < 0))
            kmin = f"({np.min(k2):.2f})"
        print(f"{run['run_id']}  {mass:.6e}   {rel:.2e}               {nfl:4d}            {kneg} {kmin}")


def main():
    root, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    runs = go26_ic.load_runs()
    data = {r["run_id"]: load(os.path.join(root, r["run_id"])) for r in runs}
    crosscheck(data, runs)
    fig_sigma(data, runs, out)
    fig_gaps(data, out)
    fig_maps(data, out)
    fig_velocity(data, out)
    print("figures in", out)


if __name__ == "__main__":
    main()
