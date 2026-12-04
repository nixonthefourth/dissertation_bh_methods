#!/usr/bin/env python3
"""
Plotter for the C++ N-body framework (port of the notebook's plot_log, cell "Loggers and Plotters").

The C++ program writes three files per run, side by side:
    <stem>.csv            the log table, one row per stored frame:
                          t | H | P_abs | L_abs | H_rel | P_rel | L_rel | x_1 | y_1 | z_1 | ... | x_N | y_N | z_N
    <stem>_segments.csv   the integrator segments (row, t, label), one line per integrator of the schedule
    <stem>_meta.json      the run description: experiment name, time unit, title, segments, output folder
                          and the complete, checked "plots" block of the experiment file

and then calls
    python3 scripts/plot_log.py <stem>_meta.json

The meta file is the single source of the plot settings, so every option is controlled from the
experiment JSON. The script can also be run by hand, on a meta file or directly on a CSV file (it then
looks for <stem>_meta.json and <stem>_segments.csv next to it and falls back on the defaults below).
Command-line options override the meta file:

    python3 scripts/plot_log.py results/figure_eight/figure_eight_meta.json
    python3 scripts/plot_log.py results/figure_eight/figure_eight.csv --format pdf --separate
    python3 scripts/plot_log.py results/plummer_barnes_hut/plummer_barnes_hut_meta.json --show

Requires NumPy and Matplotlib.
"""

import argparse
import csv
import json
import os
import sys
import textwrap
from pathlib import Path

import numpy as np

# Names of the scalar columns of the log table; the displacement columns x_k, y_k, z_k follow them
SCALAR_COLUMNS = ["t", "H", "P_abs", "L_abs", "H_rel", "P_rel", "L_rel"]

# Default plot selection, identical to the C++ loader (pipeline::PlotConfig). The loader always writes the
# complete block into the meta file, so these defaults only matter when a bare CSV file is plotted.
#   orbit_3d – orbits in 3D
#   orbit_2d – projection planes ("xy", "xz", "yz"); [] switches the 2D views off
#   h_rel, p_rel, l_rel – relative Hamiltonian drift and relative linear/angular momentum errors
#   max_bodies – largest number of orbits drawn as lines; with more bodies only a subset is drawn
#   highlight – explicit list of body numbers (counted from 1) to draw, overrides max_bodies
#   log_scale – logarithmic y-axis on the conservation panels
#   format, dpi – file type ("png", "pdf", "svg") and resolution of the saved figures
#   separate – also save every panel as a file of its own
#   show – open an interactive window after saving
#   title – figure title (None: the title from the meta file)
#   width, row_height – figure width and height of each row of panels, in inches
PLOT_DEFAULTS = {
    "orbit_3d": True,
    "orbit_2d": ["xy"],
    "h_rel": True,
    "p_rel": True,
    "l_rel": True,
    "max_bodies": 10,
    "highlight": None,
    "log_scale": True,
    "format": "png",
    "dpi": 150,
    "separate": False,
    "show": False,
    "title": None,
    "width": 16.0,
    "row_height": 5.5,
}

# Coordinate indices of every projection plane
PLANES = {"xy": (0, 1), "xz": (0, 2), "yz": (1, 2)}

# Conservation panels: (option key / column name, y label, panel title, colour)
# P_ref and L_ref are |P_0| and |L_0|, or the characteristic momenta when the initial momentum is zero.
ERROR_PANELS = [
    ("H_rel", r"$H_{rel}=|H_n-H_0|/|H_0|$", "Relative Hamiltonian drift", "tab:blue"),
    ("P_rel", r"$P_{rel}=|\hat{P}_n-\hat{P}_0|/P_{ref}$", "Relative linear momentum error", "tab:green"),
    ("L_rel", r"$L_{rel}=|\hat{L}_n-\hat{L}_0|/L_{ref}$", "Relative angular momentum error", "tab:red"),
]


# Reading a run

class Run:
    """One finished run: the log table, its segments and its description."""

    def __init__(self, csv_path, meta=None, segments=None):
        self.csv_path = Path(csv_path)
        self.meta = meta or {}

        with open(self.csv_path, newline="", encoding="utf-8") as f:
            self.columns = next(csv.reader(f))
        self.table = np.loadtxt(self.csv_path, delimiter=",", skiprows=1, ndmin=2)
        if self.table.shape[0] == 0:
            raise ValueError(f"{self.csv_path} holds no rows")
        if self.columns[:len(SCALAR_COLUMNS)] != SCALAR_COLUMNS or (len(self.columns) - len(SCALAR_COLUMNS)) % 3:
            raise ValueError(f"{self.csv_path} is not a log table (unexpected columns)")

        self.index = {name: c for c, name in enumerate(self.columns)}
        self.N = (len(self.columns) - len(SCALAR_COLUMNS)) // 3
        self.n_rows = self.table.shape[0]
        self.segments = segments if segments is not None else []      # [(first row, label), ...]

    def column(self, name):
        """One column by name, e.g. run.column("H_rel")"""
        return self.table[:, self.index[name]]

    def trajectories(self):
        """Trajectories in the (body, frame, coordinate) layout of the notebook: shape (N, rows, 3)"""
        flat = self.table[:, len(SCALAR_COLUMNS):]
        return flat.reshape(self.n_rows, self.N, 3).transpose(1, 0, 2)


def read_segments_csv(path):
    """(row, label) pairs from a <stem>_segments.csv file, or [] if there is none"""
    path = Path(path)
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return [(int(row["row"]), row["label"]) for row in csv.DictReader(f)]


def load_run(target):
    """
    Load a run from its meta file or from its CSV file.
    Returns (run, meta, folder of the meta file); meta is {} if there is no meta file.
    Paths inside the meta file are relative to the meta file itself, so a results folder can be moved.
    """
    target = Path(target)
    if target.suffix == ".json":
        meta_path = target
    else:
        meta_path = target.with_name(target.stem + "_meta.json")

    if meta_path.exists():
        with open(meta_path, encoding="utf-8") as f:
            meta = json.load(f)
        base = meta_path.parent
        csv_path = target if target.suffix == ".csv" else base / meta["files"]["csv"]
        segments = [(s["row"], s["label"]) for s in meta.get("segments", [])]
        return Run(csv_path, meta, segments), meta, base

    if target.suffix == ".json":
        raise FileNotFoundError(f"meta file not found: {target}")
    segments = read_segments_csv(target.with_name(target.stem + "_segments.csv"))
    return Run(target, {}, segments), {}, target.parent


# Drawing

def choose_bodies(traj, opts):
    """
    Choose which bodies are drawn as orbits.
    With few bodies all of them are drawn. With many, the plot would be unreadable, so the max_bodies bodies
    that stay closest to the origin over the whole run are chosen: they remain inside the plotted box,
    whereas escapers would stretch the axes and squash everything else. The choice is deterministic.
    """
    N = traj.shape[0]
    if opts["highlight"]:
        return [k - 1 for k in opts["highlight"]]       # the JSON numbers bodies from 1
    if N <= opts["max_bodies"]:
        return list(range(N))
    r_max = np.linalg.norm(traj, axis=2).max(axis=1)    # furthest distance reached by every body
    return sorted(np.argsort(r_max, kind="stable")[:opts["max_bodies"]].tolist())


class Scene:
    """Everything the panels share: trajectories, the chosen bodies, their colours and the axis limits."""

    def __init__(self, run, opts, t_unit, t_unit_name, plt):
        self.run, self.opts, self.plt = run, opts, plt
        self.t_unit_name = t_unit_name
        self.traj = run.trajectories()                  # shape (N, frames, 3)
        self.shown = choose_bodies(self.traj, opts)
        self.t_axis = run.column("t") / t_unit

        # One colour per drawn body. Bodies that share an orbit (e.g. the figure-eight) would hide one another
        # behind lines of equal width, so with up to five bodies the widths decrease from the first body to the
        # last, keeping every trajectory visible as a band inside the previous one.
        n = len(self.shown)
        self.colours = plt.cm.tab10(np.arange(n) % 10) if n <= 10 else plt.cm.turbo(np.linspace(0, 1, n))
        self.widths = np.linspace(3.0, 0.8, n) if 1 < n <= 5 else np.full(n, 1.2)

        # Common limits for every orbit view: a cube with a 10% margin around the furthest point of the drawn
        # orbits, so that lengths along different axes are directly comparable
        self.lim = 1.1 * np.abs(self.traj[self.shown]).max()
        if not np.isfinite(self.lim) or self.lim == 0.0:
            self.lim = 1.0
        self.final = self.traj[:, -1]                   # final positions of ALL bodies
        self.draw_rest = n < run.N                      # grey dots for the bodies that are not drawn
        self.inside = np.all(np.abs(self.final) < self.lim, axis=1)     # 3D axes do not clip

    def legend(self, ax):
        # Legends only on the orbit views; with more than eleven entries the legend would cover the plot
        if len(self.shown) + int(self.draw_rest) <= 11:
            ax.legend(fontsize=8, loc="upper left")

    def orbit_3d(self, fig, spec):
        """3D view: the end markers (o) lie on top of the start markers (x) for a periodic orbit"""
        ax = fig.add_subplot(*spec, projection="3d")
        if self.draw_rest:
            ax.scatter(*self.final[self.inside].T, color="grey", s=6, alpha=0.5, label="all bodies (final)")
        for c, k in enumerate(self.shown):
            x, y, z = self.traj[k].T
            ax.plot(x, y, z, color=self.colours[c], lw=self.widths[c], label=f"Body {k + 1}")
            ax.scatter(x[0], y[0], z[0], color=self.colours[c], marker="x", s=30)
            ax.scatter(x[-1], y[-1], z[-1], color=self.colours[c], s=30)
        ax.set_xlim(-self.lim, self.lim)
        ax.set_ylim(-self.lim, self.lim)
        ax.set_zlim(-self.lim, self.lim)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel("z")
        ax.set_title("Orbits in 3D (x = start, o = end)")
        self.legend(ax)
        return ax

    def projection(self, fig, spec, plane):
        """2D projection with an equal aspect ratio, so that the true shape of the orbit is preserved"""
        i, j = PLANES[plane]
        ax = fig.add_subplot(*spec)
        if self.draw_rest:
            ax.scatter(self.final[:, i], self.final[:, j], color="grey", s=6, alpha=0.5, label="all bodies (final)")
        for c, k in enumerate(self.shown):
            ax.plot(self.traj[k, :, i], self.traj[k, :, j], color=self.colours[c], lw=self.widths[c], label=f"Body {k + 1}")
            ax.scatter(self.traj[k, 0, i], self.traj[k, 0, j], color=self.colours[c], marker="x", s=40, zorder=3)
            ax.scatter(self.traj[k, -1, i], self.traj[k, -1, j], color=self.colours[c], s=40, zorder=3)
        ax.set_xlim(-self.lim, self.lim)
        ax.set_ylim(-self.lim, self.lim)
        ax.set_aspect("equal")
        ax.set_xlabel(plane[0])
        ax.set_ylabel(plane[1])
        ax.set_title(f"Orbits projected onto the {plane[0]}-{plane[1]} plane")
        ax.grid(alpha=0.3)
        self.legend(ax)
        return ax

    def error(self, fig, spec, panel):
        """
        Conservation panel. The floor of 1e-18 only keeps exact zeros (e.g. at t = 0) drawable on a
        logarithmic axis, as in Experiments 1 to 3.
        """
        key, ylabel, name, colour = panel
        ax = fig.add_subplot(*spec)
        values = self.run.column(key)
        if self.opts["log_scale"]:
            ax.semilogy(self.t_axis, np.maximum(values, 1e-18), color=colour, lw=1.2)
            # The exact zero at t = 0 would otherwise stretch the axis down to the floor and squash the actual
            # error curve, so the axis starts one decade below the smallest non-zero value
            positive = values[values > 0]
            if positive.size:
                ax.set_ylim(bottom=max(1e-18, positive.min() / 10))
            ax.grid(alpha=0.3, which="both")
        else:
            ax.plot(self.t_axis, values, color=colour, lw=1.2)
            ax.grid(alpha=0.3)

        # Hot-swap schedules: shade every integrator segment and name it at the top of the panel
        segments = self.run.segments
        if len(segments) > 1:
            bounds = [row for row, _ in segments] + [self.run.n_rows - 1]
            for s, (row, label) in enumerate(segments):
                t_a, t_b = self.t_axis[bounds[s]], self.t_axis[bounds[s + 1]]
                ax.axvspan(t_a, t_b, color=self.plt.cm.tab10(s % 10), alpha=0.08, lw=0)
                ax.text(0.5 * (t_a + t_b), 1.0, label, transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=8)

        ax.set_xlabel(f"time ({self.t_unit_name})")
        ax.set_ylabel(ylabel)
        ax.set_title(name, pad=14 if len(segments) > 1 else 6)
        return ax


def panel_rows(opts):
    """Panels of the two rows: orbit views on top, conservation errors underneath (as in Experiment 1)"""
    orbit_panels = (["3d"] if opts["orbit_3d"] else []) + list(opts["orbit_2d"] or [])
    error_panels = [p for p in ERROR_PANELS if opts[p[0].lower()]]
    return [panels for panels in (orbit_panels, error_panels) if panels]


def draw(scene, fig, spec, panel):
    if panel == "3d":
        return scene.orbit_3d(fig, spec)
    if panel in PLANES:
        return scene.projection(fig, spec, panel)
    return scene.error(fig, spec, panel)


def panel_name(panel):
    """File-name suffix of a panel: orbit_3d, orbit_xy, h_rel, ..."""
    if panel == "3d":
        return "orbit_3d"
    if panel in PLANES:
        return f"orbit_{panel}"
    return panel[0].lower()


def plot_combined(scene, rows, title):
    """
    The figure of the notebook's plot_log: each row is a sub-figure with its own number of columns, so that
    e.g. one 3D view and two projections on top can sit above three conservation panels underneath.
    """
    plt, opts = scene.plt, scene.opts
    fig = plt.figure(figsize=(opts["width"], opts["row_height"] * len(rows)), layout="constrained")
    subfigs = fig.subfigures(len(rows), 1, squeeze=False)[:, 0]
    for subfig, panels in zip(subfigs, rows):
        for idx, panel in enumerate(panels):
            draw(scene, subfig, (1, len(panels), idx + 1), panel)
    fig.suptitle(title)
    return fig


def plot_separate(scene, rows, title):
    """Every panel as a figure of its own (for reports): yields (panel name, figure)"""
    plt, opts = scene.plt, scene.opts
    h = opts["row_height"]
    for panels in rows:
        for panel in panels:
            is_orbit = panel == "3d" or panel in PLANES
            w = h * (1.1 if is_orbit else 1.4)
            fig = plt.figure(figsize=(w, h), layout="constrained")
            draw(scene, fig, (1, 1, 1), panel)
            fig.suptitle(textwrap.fill(title, width=max(30, int(w * 13))), fontsize=9)    # a single panel is narrow
            yield panel_name(panel), fig


# Command line

def parse_args(argv):
    p = argparse.ArgumentParser(description="Plot a run of the C++ N-body framework from its meta or CSV file.")
    p.add_argument("target", help="<stem>_meta.json written by the C++ program, or the <stem>.csv log table")
    p.add_argument("--out", help="output folder for the figures (default: files.plot_dir of the meta file, "
                                 "else the folder of the CSV file)")
    p.add_argument("--format", choices=["png", "pdf", "svg"], help="file type of the figures")
    p.add_argument("--dpi", type=int, help="resolution of raster figures")
    p.add_argument("--separate", action=argparse.BooleanOptionalAction, default=None,
                   help="also save every panel as a file of its own")
    p.add_argument("--show", action=argparse.BooleanOptionalAction, default=None,
                   help="open an interactive window after saving")
    p.add_argument("--title", help="figure title")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)

    try:
        run, meta, base = load_run(args.target)
    except (OSError, ValueError, KeyError) as exc:
        print(f"plot_log: cannot read the run: {exc}", file=sys.stderr)
        return 1

    # Plot settings: defaults < meta file (the experiment's "plots" block) < command line
    opts = {**PLOT_DEFAULTS, **meta.get("plots", {})}
    for key in ("format", "dpi", "separate", "show", "title"):
        if getattr(args, key) is not None:
            opts[key] = getattr(args, key)
    if opts["orbit_2d"] is True:
        opts["orbit_2d"] = ["xy"]
    if opts["highlight"] and not all(1 <= k <= run.N for k in opts["highlight"]):
        print(f"plot_log: 'highlight' must list body numbers between 1 and {run.N}", file=sys.stderr)
        return 1

    # The interactive backend is only needed for --show; Agg works without a display (e.g. over SSH)
    try:
        import matplotlib
        if not opts["show"]:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print(f"plot_log: matplotlib is not installed for {sys.executable}.\n"
              f"Install it with '{sys.executable} -m pip install matplotlib', or point the C++ program at an\n"
              f"interpreter that has it (\"output.python\" in the experiment file, or NBODY_PYTHON).", file=sys.stderr)
        return 4

    rows = panel_rows(opts)
    if not rows:
        print("plot_log: every panel is switched off in the plots block; nothing to draw")
        return 0

    files = meta.get("files", {})
    stem = files.get("stem", run.csv_path.stem)
    if args.out:
        out_dir = Path(args.out)
    elif "plot_dir" in files:
        out_dir = Path(os.path.normpath(base / files["plot_dir"]))
    else:
        out_dir = run.csv_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    title = opts["title"] or meta.get("title") or stem
    time = meta.get("time", {})
    scene = Scene(run, opts, time.get("unit", 1.0), time.get("unit_name", "simulation time units"), plt)
    save = {"dpi": opts["dpi"]} if opts["format"] == "png" else {}

    fig = plot_combined(scene, rows, title)
    path = out_dir / f"{stem}.{opts['format']}"
    fig.savefig(path, **save)
    print(f"plot_log: saved {path}")
    if not opts["show"]:
        plt.close(fig)

    if opts["separate"]:
        for name, fig in plot_separate(scene, rows, title):
            path = out_dir / f"{stem}_{name}.{opts['format']}"
            fig.savefig(path, **save)
            print(f"plot_log: saved {path}")
            plt.close(fig)     # only the combined figure is shown interactively

    if opts["show"]:
        plt.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())
