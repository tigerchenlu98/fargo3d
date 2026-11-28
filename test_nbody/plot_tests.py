#!/usr/bin/env python3
"""Figures and summary table for the FARGO3D N-body integrator tests.

Usage: python3 plot_tests.py [results_dir] [figures_dir]
       (defaults: results figures)

Reads the output of nbody_test (see run_tests.sh and README.md) and writes
to figures_dir:

  kepler.pdf/.png              Relative energy error and position error
                               (against the exact Kepler solution) versus
                               time, for a planet at 3, 1 and 0.6 AU
                               (e = 0.05) and at 3 AU with e = 0.9.
  drift_vs_a.pdf/.png          Energy error at the end of the run versus
                               semi-major axis (e = 0.05). At a fixed
                               timestep h the truncation error of a
                               fifth-order method grows per step as
                               (Omega h)^6, i.e. as a^-9.
  outer_solar_system.pdf/.png  Relative energy and angular momentum error
                               versus time for the outer solar system.
  summary.md                   Final errors and cost per hydro step.

The exact Kepler solution is evaluated in 60-digit Decimal arithmetic, from
the exact initial state (the doubles written by nbody_test, converted
exactly) and the exact elapsed time (t_hi + t_lo), so the reference itself
does not contribute to the plotted errors.

Time is shown in years: with FARGO3D's scale-free units (G = MSTAR = 1,
R0 = 1 AU) one year is 2*pi time units.
"""
import math
import os
import sys
from decimal import Decimal as D, getcontext

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# --------------------------------------------------------------------------
# Style. Series colours are slots 1 and 2 of a colour-blind-safe categorical
# palette; text, axes and grid use neutral inks.
COLORS = {"ias15": "#257de0", "rk5": "#f47230"}
LABELS = {"ias15": "IAS15", "rk5": "RK5"}
INTEGRATORS = ("ias15", "rk5")
TEXT, TEXT2 = "#191919", "#666666"
AXIS, GRID, GUIDE = "#b3b3b3", "#e6e6e6", "#8c8c8c"

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.size": 8,
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "legend.fontsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "text.color": TEXT,
    "axes.labelcolor": TEXT,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 0.6,
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "grid.linestyle": "-",
    "lines.linewidth": 1.4,
    "lines.solid_capstyle": "round",
    "lines.solid_joinstyle": "round",
    "legend.frameon": False,
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
})

YEAR = 2.0 * math.pi  # code time units per year

# --------------------------------------------------------------------------
# Exact Kepler solution in Decimal arithmetic.
getcontext().prec = 60
PI = D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")
TWOPI = 2 * PI
EPS = D(10) ** -58


def _sincos(x):
    x = x % TWOPI
    if x > PI:
        x -= TWOPI
    s, c = x, D(1)
    ts, tc, x2, i = x, D(1), x * x, 1
    while True:
        ts = -ts * x2 / ((2 * i) * (2 * i + 1))
        tc = -tc * x2 / ((2 * i - 1) * (2 * i))
        if abs(ts) < EPS and abs(tc) < EPS:
            return s, c
        s += ts
        c += tc
        i += 1


def _eccentric_anomaly(M, e):
    M = M % TWOPI
    E = PI if e > D("0.8") else M
    for _ in range(200):
        s, c = _sincos(E)
        dE = (E - e * s - M) / (1 - e * c)
        E -= dE
        if abs(dE) < EPS:
            break
    return E


def kepler_position_error(meta, rows):
    """|r - r_exact| / a at each checkpoint (rows[0] is the initial state)."""
    mu = 1 + D(float(meta["m"]))                      # G = MSTAR = 1
    x0, y0, vx0, vy0 = (D(float(rows[0][k])) for k in (5, 6, 8, 9))
    if y0 != 0 or vx0 != 0:
        raise ValueError("Kepler run must start at pericenter (y = vx = 0).")
    a = 1 / (2 / x0 - vy0 * vy0 / mu)
    e = 1 - x0 / a
    n = (mu / a ** 3).sqrt()
    b = a * (1 - e * e).sqrt()
    err = []
    for r in rows[1:]:
        t = D(float(r[1])) + D(float(r[2]))
        s, c = _sincos(_eccentric_anomaly(n * t, e))
        dx = a * (c - e) - D(float(r[5]))
        dy = b * s - D(float(r[6]))
        err.append(float((dx * dx + dy * dy).sqrt() / a))
    return np.array(err)


# --------------------------------------------------------------------------
# Reading results.
def read_run(path):
    meta, rows, cost, rebound = {}, [], {}, {}
    with open(path) as f:
        for line in f:
            if line.startswith("# integrator="):
                meta = dict(kv.split("=", 1) for kv in line[1:].split())
            elif line.startswith("# rebound_version="):
                rebound = dict(kv.split("=", 1) for kv in line[1:].split())
            elif line.startswith("# hydro_steps="):
                cost = dict(kv.split("=", 1) for kv in line[1:].split())
            elif line.startswith("#") or not line.strip():
                continue
            else:
                rows.append(line.split())
    if not meta or len(rows) < 2:
        raise ValueError(f"{path}: incomplete run")
    data = np.array([[float(v) for v in r[:5]] for r in rows[1:]])
    run = {
        "meta": meta,
        "rebound": rebound,
        "cost": cost,
        "rows": rows,
        "t_yr": (data[:, 1] + data[:, 2]) / YEAR,
        "dE": np.abs(data[:, 3]),
        "dL": np.abs(data[:, 4]),
    }
    if meta["system"] == "kepler":
        run["dr"] = kepler_position_error(meta, rows)
    return run


def load(results_dir, name):
    runs = {}
    for integ in INTEGRATORS:
        path = os.path.join(results_dir, f"{name}_{integ}.txt")
        if os.path.exists(path):
            try:
                runs[integ] = read_run(path)
            except ValueError as err:
                print(f"skipping {path}: {err}")
    return runs


def steps_per_orbit(meta):
    a, m, dt = float(meta["a"]), float(meta["m"]), float(meta["dt"])
    return 2 * math.pi * math.sqrt(a ** 3 / (1 + m)) / dt


# --------------------------------------------------------------------------
# Plot helpers.
def loglog_series(ax, x, y, integ):
    keep = y > 0
    ax.loglog(x[keep], y[keep], color=COLORS[integ], label=LABELS[integ])


def slope_guide(ax, x, x_ref, y_ref, power):
    """Dotted reference line y ∝ x^power through (x_ref, y_ref), drawn over x.
    It is identified in the legend (see guide_handle), not labelled inline."""
    x = np.asarray(x)
    ax.loglog(x, y_ref * (x / x_ref) ** power, color=GUIDE, lw=0.8, ls=":", zorder=1)


def series_handles():
    return [plt.Line2D([], [], color=COLORS[i], lw=1.4, label=LABELS[i]) for i in INTEGRATORS]


def guide_handle(label):
    return plt.Line2D([], [], color=GUIDE, lw=0.8, ls=":", label=label)


def finish_log_axis(ax):
    ax.grid(True, which="major")
    ax.grid(False, which="minor")
    ax.tick_params(which="both", direction="out")


def layout_with_legend(fig, top, extra=(), **pads):
    """tight_layout below `top` (figure fraction), legend centred above it."""
    fig.tight_layout(rect=(0, 0, 1, top), **pads)
    handles = series_handles() + list(extra)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0),
               ncol=len(handles), handlelength=2.0, columnspacing=2.0)


def fmt_years(t):
    k = round(math.log10(t))
    return f"$10^{{{k}}}$" if abs(t / 10 ** k - 1) < 0.01 else f"{t:,.0f}"


def save(fig, figures_dir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figures_dir, f"{name}.{ext}"))
    plt.close(fig)
    print(f"wrote {os.path.join(figures_dir, name)}.pdf/.png")


# --------------------------------------------------------------------------
# Figures.
KEPLER_PANELS = [
    ("kepler_a3.0_e0.05", "$a = 3$ AU, $e = 0.05$"),
    ("kepler_a1.0_e0.05", "$a = 1$ AU, $e = 0.05$"),
    ("kepler_a0.6_e0.05", "$a = 0.6$ AU, $e = 0.05$"),
    ("kepler_a3.0_e0.9", "$a = 3$ AU, $e = 0.9$"),
]


def plot_kepler(results_dir, figures_dir):
    panels = [(load(results_dir, n), title) for n, title in KEPLER_PANELS]
    panels = [(runs, title) for runs, title in panels if runs]
    if not panels:
        return
    ncol = len(panels)
    fig, axes = plt.subplots(2, ncol, figsize=(1.8 * ncol + 0.3, 3.9),
                             sharex=True, sharey="row", squeeze=False)
    for j, (runs, title) in enumerate(panels):
        ax_e, ax_r = axes[0, j], axes[1, j]
        meta = next(iter(runs.values()))["meta"]
        ax_e.set_title(f"{title}\n$\\approx${steps_per_orbit(meta):.0f} steps per orbit",
                       color=TEXT, pad=4)
        for integ, run in runs.items():
            loglog_series(ax_e, run["t_yr"], run["dE"], integ)
            loglog_series(ax_r, run["t_yr"], run["dr"], integ)
        if "rk5" in runs:
            # Reference slope, offset above the RK5 curve so both stay visible.
            r = runs["rk5"]
            slope_guide(ax_e, r["t_yr"], r["t_yr"][-1], 30 * r["dE"][-1], 1.0)
        for ax in (ax_e, ax_r):
            finish_log_axis(ax)
        ax_r.set_xlabel("Time [yr]")
    axes[0, 0].set_ylabel(r"$|\Delta E / E|$")
    axes[1, 0].set_ylabel(r"$|\mathbf{r} - \mathbf{r}_\mathrm{Kepler}|\,/\,a$")
    fig.align_ylabels(axes[:, 0])
    layout_with_legend(fig, top=0.93, extra=[guide_handle(r"$\propto t$")], h_pad=0.8, w_pad=0.6)
    save(fig, figures_dir, "kepler")


def plot_drift_vs_a(results_dir, figures_dir):
    names = sorted(n[:-len("_ias15.txt")] for n in os.listdir(results_dir)
                   if n.startswith("kepler_") and n.endswith("_e0.05_ias15.txt"))
    pts = {i: [] for i in INTEGRATORS}
    meta = None
    for name in names:
        for integ, run in load(results_dir, name).items():
            meta = run["meta"]
            pts[integ].append((float(meta["a"]), run["dE"][-1], run["t_yr"][-1]))
    if meta is None or len(pts["rk5"]) < 2:
        return
    fig, ax = plt.subplots(figsize=(3.4, 2.7))
    for integ in INTEGRATORS:
        if not pts[integ]:
            continue
        a, dE, _ = map(np.array, zip(*sorted(pts[integ])))
        ax.loglog(a, dE, color=COLORS[integ], label=LABELS[integ], marker="o", ms=5,
                  mec="white", mew=1.0)
    a, dE, t = map(np.array, zip(*sorted(pts["rk5"])))
    slope = np.polyfit(np.log10(a), np.log10(dE), 1)[0]
    print(f"RK5 energy drift vs a: fitted power-law slope {slope:.2f} (expected -9)")
    # a^-9 reference, offset below the RK5 points so both stay visible.
    a_line = np.logspace(math.log10(a.min()), math.log10(a.max()), 21)
    slope_guide(ax, a_line, a[0], 0.05 * dE[0], -9.0)
    finish_log_axis(ax)
    ax.set_xlabel("Semi-major axis $a$ [AU]")
    ax.set_ylabel(rf"$|\Delta E / E|$ after {fmt_years(t[-1])} yr")
    ax.set_xticks(a)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    dt, m = float(meta["dt"]), float(meta["m"])
    top = ax.secondary_xaxis(
        "top",
        functions=(lambda x: 2 * np.pi * np.sqrt(np.maximum(x, 1e-30) ** 3 / (1 + m)) / dt,
                   lambda s: (np.maximum(s, 1e-30) * dt / (2 * np.pi)) ** (2 / 3) * (1 + m) ** (1 / 3)))
    top.set_xlabel("Hydro steps per orbit", color=TEXT)
    top.set_xticks([100, 200, 400, 800])
    top.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    top.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    top.tick_params(which="both", colors=TEXT2)
    ax.legend(handles=series_handles() + [guide_handle(
        rf"$\propto a^{{-9}}$ (RK5 fit: $a^{{{slope:.2f}}}$)")], loc="upper right", handlelength=2.0)
    fig.tight_layout()
    save(fig, figures_dir, "drift_vs_a")


def plot_oss(results_dir, figures_dir):
    runs = load(results_dir, "oss")
    if not runs:
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.5), sharex=True, sharey=True)
    for integ, run in runs.items():
        loglog_series(axes[0], run["t_yr"], run["dE"], integ)
        loglog_series(axes[1], run["t_yr"], run["dL"], integ)
    axes[0].set_ylabel(r"$|\Delta E / E|$")
    axes[1].set_ylabel(r"$|\Delta \mathbf{L}| / |\mathbf{L}|$")
    axes[0].set_title("Energy", color=TEXT)
    axes[1].set_title("Angular momentum", color=TEXT)
    for ax in axes:
        finish_log_axis(ax)
        ax.set_xlabel("Time [yr]")
    layout_with_legend(fig, top=0.88, w_pad=1.5)
    save(fig, figures_dir, "outer_solar_system")


def write_summary(results_dir, figures_dir):
    lines = [
        "| Test | Integrator | Time [yr] | Steps per orbit | abs(dE/E) | abs(dL)/abs(L) | abs(r - r_Kepler)/a | us per hydro step |",
        "|---|---|---|---|---|---|---|---|",
    ]
    names = sorted({n.rsplit("_", 1)[0] for n in os.listdir(results_dir) if n.endswith(".txt")})
    versions = set()
    for name in names:
        for integ, run in load(results_dir, name).items():
            meta = run["meta"]
            if run["rebound"]:
                versions.add((run["rebound"]["rebound_version"], run["rebound"]["rebound_githash"]))
            spo = f"{steps_per_orbit(meta):.0f}" if meta["system"] == "kepler" else "-"
            dr = f"{run['dr'][-1]:.2e}" if "dr" in run else "-"
            cost = run["cost"].get("us_per_hydro_step", "-")
            lines.append(f"| {name} | {LABELS[integ]} | {run['t_yr'][-1]:.4g} | {spo} | "
                         f"{run['dE'][-1]:.2e} | {run['dL'][-1]:.2e} | {dr} | {cost} |")
    head = [f"IAS15: REBOUND {v} (git {h})" for v, h in sorted(versions)]
    text = "\n".join(head + [""] + lines) + "\n" if head else "\n".join(lines) + "\n"
    with open(os.path.join(figures_dir, "summary.md"), "w") as f:
        f.write(text)
    print(text)


def main():
    results_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
    figures_dir = sys.argv[2] if len(sys.argv) > 2 else "figures"
    os.makedirs(figures_dir, exist_ok=True)
    plot_kepler(results_dir, figures_dir)
    plot_drift_vs_a(results_dir, figures_dir)
    plot_oss(results_dir, figures_dir)
    write_summary(results_dir, figures_dir)


if __name__ == "__main__":
    main()
