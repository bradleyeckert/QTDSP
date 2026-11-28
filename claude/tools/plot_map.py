#!/usr/bin/env python3
"""Figure for the demo in results/: the full rate-time map plus a close-up of
each detected chirp.  Optional helper; nothing in the C code depends on it.

    python3 tools/plot_map.py results/demo results/zoom1 results/zoom2 results/zoom3
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
# one hue, light -> dark; near zero recedes into the white surface
RAMP = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
CMAP = LinearSegmentedColormap.from_list("blue", RAMP)


def load(prefix):
    path = prefix + "_map.csv"
    with open(path) as f:
        head = f.readline()
    t0, t1 = float(head.split("from")[1].split("to")[0]), float(head.split("to")[1].split("s;")[0])
    a = np.loadtxt(path, delimiter=",", comments="#")
    return a[:, 0], a[:, 1:], t0, t1


def peaks(prefix):
    return np.atleast_2d(np.loadtxt(prefix + "_peaks.csv", delimiter=",", skiprows=1))


def main(full, zooms):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.linewidth": 0.8})
    fig = plt.figure(figsize=(11, 7.6), dpi=150)
    gs = fig.add_gridspec(2, len(zooms), height_ratios=[1.25, 1], hspace=0.42, wspace=0.28,
                          left=0.07, right=0.93, top=0.84, bottom=0.08)
    rates, img, t0, t1 = load(full)
    pk = peaks(full)
    vmax = 12.0

    ax = fig.add_subplot(gs[0, :])
    im = ax.imshow(img, aspect="auto", cmap=CMAP, vmin=0, vmax=vmax, extent=[t0, t1, len(rates), 0],
                   interpolation="nearest")
    # rows are uniform in 1/rate (down-chirps above, up-chirps below), so
    # label a few of them by rate
    half = len(rates) // 2
    want = [-0.3, -0.5, 0.5, 0.3]
    rows = [int(np.argmin(np.abs(rates - w))) for w in want] + [half]
    ax.set_yticks(rows)
    ax.set_yticklabels([f"{w:+.1f}".replace("-", "\u2212") for w in want] + ["\u22131.5"])
    ax.set_ylabel("chirp rate (e-folds/s)")
    ax.set_xlabel("time the chirp crosses the reference frequency (s)")
    ax.tick_params(length=0)
    for k in range(min(3, len(pk))):
        t, r, lp = pk[k, 0], pk[k, 1], pk[k, 3]
        row = int(np.argmin(np.abs(rates - r)))
        ax.plot([t], [row], "o", ms=13, mfc="none", mec=INK, mew=1.0)
        ax.annotate(f"{r:+.2f} e/s at {t:.2f} s\n−log₁₀ p = {lp:.1f}", (t, row), xytext=(10, 0),
                    textcoords="offset points", va="center", fontsize=8.5, color=INK)
    ax.set_title("Every chirp rate, every instant: three chirps 15–19 dB below the noise",
                 loc="left", fontsize=10, color=INK, pad=6)
    cb = fig.colorbar(im, ax=ax, pad=0.012, fraction=0.03)
    cb.set_label("−log₁₀ p (one cell)", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)

    for i, z in enumerate(zooms):
        zr, zi, a, b = load(z)
        zp = peaks(z)[0]
        axz = fig.add_subplot(gs[1, i])
        axz.imshow(zi, aspect="auto", cmap=CMAP, vmin=0, vmax=max(vmax, zp[3]),
                   extent=[(a - zp[0]) * 1e3, (b - zp[0]) * 1e3, len(zr), 0], interpolation="nearest")
        ticks = np.linspace(0, len(zr) - 1, 5).astype(int)
        axz.set_yticks(ticks)
        axz.set_yticklabels([f"{zr[j]:+.3f}".replace("-", "\u2212") for j in ticks])
        axz.set_xlim(-60, 60)
        axz.set_xlabel("time from the peak (ms)")
        if i == 0:
            axz.set_ylabel("chirp rate (e-folds/s)")
        axz.tick_params(length=0)
        axz.set_title(f"{zp[1]:+.2f} e/s at {zp[0]:.3f} s".replace("-", "\u2212"), loc="left", fontsize=9.5, color=INK)

    fig.text(0.07, 0.957, "Log-dispersion transform of a synthetic recording", fontsize=13, color=INK,
             weight="bold")
    fig.text(0.07, 0.94, "131 s of white noise at 1 kHz with three exponential chirps buried in it. Below: each "
             "detection up close;\nthe slanted ridge is how a chirp looks to a trial rate that is slightly wrong.",
             fontsize=8.8, color=INK2, va="top")
    fig.savefig(full + "_map.png", facecolor="white")
    print("wrote", full + "_map.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
