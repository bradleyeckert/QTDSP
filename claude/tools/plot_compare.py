#!/usr/bin/env python3
"""Side-by-side rate-vs-time maps of the two versions of the algorithm, from
the files written by build/ldt_compare.  Needs numpy, scipy, matplotlib.

    plot_compare.py maps <prefix> <out.png> [R,t_samples,label ...]
    plot_compare.py zoom <prefix> <out.png>  R,t_samples,label ...
    plot_compare.py psf  <prefix> <out.png>

"original"     = the sim/sa_app.c pipeline;  "extra crispy" = the transform.

Both are shown in the same currency, -log10 p for one cell.  The transform's
output is a unit exponential in noise, so its p is exact.  The original has
no calibrated scale, so each of its rows is fitted with a gamma distribution
(by its own mean and variance) and p is read from that.  On noise alone that
fit puts 1.3% of cells beyond its 1% point and 0.18% beyond its 0.1% point,
i.e. it flatters the original slightly.
"""
import struct
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
CMAP = LinearSegmentedColormap.from_list(
    "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
NAMES = ("Original", "Extra crispy")
LN10 = np.log(10.0)


def load(path):
    rows = []
    with open(path, "rb") as f:
        while True:
            h = f.read(28)
            if len(h) < 28:
                break
            R, dt, t0, cnt = struct.unpack("<dddI", h)
            rows.append((R, dt, t0, np.frombuffer(f.read(4 * cnt), dtype="<f4").astype(float)))
    return rows


def significance(prefix):
    """Both maps as lists of (R, dt, t0, -log10 p)."""
    orig, crisp = load(prefix + "_orig.bin"), load(prefix + "_crisp.bin")
    o = []
    for R, dt, t0, v in orig:
        core = v[600:-600] if len(v) > 2400 else v      # skip start-up and run-out
        m, var = core.mean(), core.var()
        o.append((R, dt, t0, -stats.gamma.logsf(v, m * m / var, scale=var / m) / LN10))
    c = [(R, dt, t0, v / LN10) for R, dt, t0, v in crisp]
    return o, c


def grid(rows, ta, tb, ncol, pool=True):
    """Put rows on a common time grid: the largest value in each column, or
    linear interpolation where a column holds no sample."""
    edges = np.linspace(ta, tb, ncol + 1)
    ctr = 0.5 * (edges[:-1] + edges[1:])
    img = np.zeros((len(rows), ncol))
    for i, (R, dt, t0, v) in enumerate(rows):
        t = t0 + dt * np.arange(len(v))
        line = np.interp(ctr, t, v, left=0.0, right=0.0)
        if pool and dt < (tb - ta) / ncol:
            idx = np.searchsorted(edges, t) - 1
            ok = (idx >= 0) & (idx < ncol)
            np.maximum.at(line, idx[ok], v[ok])
        img[i] = line
    return img


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.linewidth": 0.8})


def rticks(ax, Rs, want):
    ax.set_yticks([int(np.argmin(np.abs(Rs - w))) + 0.5 for w in want])
    ax.set_yticklabels([f"{w:+.2f}".replace("-", "−") for w in want])
    ax.tick_params(length=0)


def parse(args):
    out = []
    for a in args:
        R, t, lab = a.split(",", 2)
        out.append((float(R), float(t), lab))
    return out


def maps(prefix, out, truth):
    style()
    o, c = significance(prefix)
    Rs = np.array([r[0] for r in o])
    tb = max(r[2] + r[1] * len(r[3]) for r in c)
    imgs = [grid(o, 0, tb, 1000), grid(c, 0, tb, 1000)]
    vmax = 12.0
    fig, axes = plt.subplots(2, 1, figsize=(11, 7.8), dpi=150, sharex=True)
    fig.subplots_adjust(left=0.07, right=0.90, top=0.86, bottom=0.08, hspace=0.22)
    for ax, img, name in zip(axes, imgs, NAMES):
        im = ax.imshow(img, aspect="auto", cmap=CMAP, vmin=1.5, vmax=vmax, interpolation="nearest",
                       extent=[0, tb / 1000, len(Rs), 0])
        rticks(ax, Rs, [-0.3, -0.4, -0.5, -0.6, -0.7])
        ax.set_ylabel("chirp rate R (N = 1024)")
        ax.set_title(name, loc="left", fontsize=10.5, color=INK, pad=5)
        for R, t, lab in truth:
            row = int(np.argmin(np.abs(Rs - R))) + 0.5
            ax.plot([t / 1000], [row], "o", ms=15, mfc="none", mec=INK, mew=0.9)
            if ax is axes[0]:
                ax.annotate(lab, (t / 1000, row), xytext=(12, 0), textcoords="offset points",
                            va="center", fontsize=8.5, color=INK)
    axes[1].set_xlabel("time the chirp crosses the reference frequency (thousands of samples)")
    cax = fig.add_axes([0.915, 0.08, 0.012, 0.78])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("−log₁₀ p, one cell (scale stops at 12)", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    fig.text(0.07, 0.955, "The same recording through both versions", fontsize=13, color=INK, weight="bold")
    fig.text(0.07, 0.938, "65 536 samples of white noise with three down-chirps buried in it (circled). "
             "Same rate grid, same time axis, same colour scale.", fontsize=8.8, color=INK2, va="top")
    fig.savefig(out, facecolor="white")
    print("wrote", out)
    for name, rows in zip(NAMES, (o, c)):
        for R, t, lab in truth:
            best = 0.0
            for Rr, dt, t0, v in rows:
                if abs(Rr - R) < 0.004:
                    tt = t0 + dt * np.arange(len(v))
                    sel = np.abs(tt - t) < 40
                    if sel.any():
                        best = max(best, v[sel].max())
            print(f"  {name:13s} {lab:28s} peak -log10 p = {best:5.1f}")


def zoom(prefix, out, truth):
    style()
    o, c = significance(prefix)
    Rs = np.array([r[0] for r in o])
    half_t, half_r = 250.0, 0.035
    fig, axes = plt.subplots(2, len(truth), figsize=(11, 6.6), dpi=150)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.84, bottom=0.09, hspace=0.30, wspace=0.30)
    for j, (R, t, lab) in enumerate(truth):
        sel = np.where(np.abs(Rs - R) <= half_r)[0]
        for i, rows in enumerate((o, c)):
            sub = [rows[k] for k in sel]
            img = grid(sub, t - half_t, t + half_t, 250, pool=False)
            ax = axes[i, j]
            im = ax.imshow(img, aspect="auto", cmap=CMAP, vmin=1.5, vmax=12, interpolation="nearest",
                           extent=[-half_t, half_t, len(sel), 0])
            rr = Rs[sel]
            rticks(ax, rr, [round(R - 0.02, 2), round(R, 2), round(R + 0.02, 2)])
            ax.set_title(f"{NAMES[i]}: {lab}", loc="left", fontsize=9.3, color=INK)
            if i == 1:
                ax.set_xlabel("samples from the true crossing time")
            if j == 0:
                ax.set_ylabel("chirp rate R")
    cax = fig.add_axes([0.915, 0.09, 0.012, 0.75])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("−log₁₀ p, one cell (scale stops at 12)", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    fig.text(0.08, 0.955, "Close-ups of the three chirps", fontsize=13, color=INK, weight="bold")
    fig.text(0.08, 0.935, "Each panel is centred on where the chirp truly is: ±250 samples, ±0.035 in R. "
             "Top row original, bottom row extra crispy.", fontsize=8.8, color=INK2, va="top")
    fig.savefig(out, facecolor="white")
    print("wrote", out)


def psf(prefix, out):
    """Noise-free chirp: each version's response, in dB below its own peak."""
    style()
    orig, crisp = load(prefix + "_orig.bin"), load(prefix + "_crisp.bin")
    Rs = np.array([r[0] for r in orig])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.9), dpi=150, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.80, bottom=0.12, wspace=0.12)
    half_t = 400.0
    for ax, rows, name in zip(axes, (orig, crisp), NAMES):
        pk, ir, tpk = 0.0, 0, 0.0
        for i, (R, dt, t0, v) in enumerate(rows):
            j = int(v.argmax())
            if v[j] > pk:
                pk, ir, tpk = v[j], i, t0 + dt * j
        img = grid(rows, tpk - half_t, tpk + half_t, 400, pool=False)
        db = 10 * np.log10(np.maximum(img, 1e-30) / pk)
        im = ax.imshow(db, aspect="auto", cmap=CMAP, vmin=-30, vmax=0, interpolation="nearest",
                       extent=[-half_t, half_t, len(Rs), 0])
        rticks(ax, Rs, [-0.46, -0.48, -0.50, -0.52, -0.54])
        ax.set_xlabel("samples from the peak")
        ax.set_xticks([-300, -150, 0, 150, 300])
        # half-power extent in R (at the peak time) and in time (at the peak rate)
        col = np.array([np.interp(tpk, r[2] + r[1] * np.arange(len(r[3])), r[3]) for r in rows])
        wr = np.ptp(Rs[col > 0.5 * pk]) if (col > 0.5 * pk).sum() > 1 else abs(Rs[1] - Rs[0])
        R, dt, t0, v = rows[ir]
        wt = dt * max(1, (v > 0.5 * pk).sum())
        ax.set_title(f"{name}: peak at R = {Rs[ir]:+.4f}".replace("-", "−") +
                     f"\nhalf-power size {wr:.4f} in R × {wt:.0f} samples", loc="left", fontsize=9.5,
                     color=INK)
        print(f"  {name:13s} peak R={Rs[ir]:+.4f} t={tpk:.1f}  half-power {wr:.4f} in R x {wt:.1f} samples")
    axes[0].set_ylabel("chirp rate R (N = 1024)")
    cax = fig.add_axes([0.915, 0.12, 0.012, 0.68])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("dB below each map's own peak", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    fig.text(0.08, 0.945, "Response to one clean chirp (sim/bin/chirp.txt)", fontsize=13, color=INK,
             weight="bold")
    fig.text(0.08, 0.915, "No noise, so this is each version's point-spread function: how sharply it "
             "pins down a chirp's rate and time.", fontsize=8.8, color=INK2, va="top")
    fig.savefig(out, facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    kind, prefix, out = sys.argv[1:4]
    if kind == "maps":
        maps(prefix, out, parse(sys.argv[4:]))
    elif kind == "zoom":
        zoom(prefix, out, parse(sys.argv[4:]))
    else:
        psf(prefix, out)
