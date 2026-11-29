#!/usr/bin/env python3
"""Spectrograms of a recording before and after ldt_disperse, on a log
frequency axis (where an exponential chirp is a straight line).

    plot_audio.py in.wav out.wav figure.png [seconds_of_padding_in_out]
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.io import wavfile
from scipy.signal import spectrogram

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
CMAP = LinearSegmentedColormap.from_list(
    "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])


def load(path):
    fs, x = wavfile.read(path)
    x = x.astype(float)
    if x.ndim > 1:
        x = x[:, 0]
    return fs, x / (np.abs(x).max() or 1.0)


def main(a, b, out, pad):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.linewidth": 0.8})
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.6), dpi=150, sharex=True)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.86, bottom=0.09, hspace=0.25)
    for ax, path, shift, name in zip(axes, (a, b), (0.0, pad), ("Input", "Output")):
        fs, x = load(path)
        f, t, S = spectrogram(x, fs, nperseg=2048, noverlap=1792, window="hann")
        db = 10 * np.log10(S / S.max() + 1e-12)
        im = ax.pcolormesh(t - shift, f[1:], db[1:], cmap=CMAP, vmin=-70, vmax=0, shading="auto", rasterized=True)
        ax.set_yscale("log")
        ax.set_ylim(50, 20000)
        ax.set_yticks([100, 1000, 10000])
        ax.set_yticklabels(["100 Hz", "1 kHz", "10 kHz"])
        ax.tick_params(length=0, which="both")
        ax.set_title(name, loc="left", fontsize=10.5, color=INK, pad=5)
    axes[1].set_xlabel("time on the input's clock (s)")
    cax = fig.add_axes([0.915, 0.09, 0.012, 0.77])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("dB below the loudest point", color=INK2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0)
    fig.text(0.08, 0.955, "Audio through the transform's kernel", fontsize=13, color=INK, weight="bold")
    fig.text(0.08, 0.936, "Three clicks, two tone bursts and a noise burst, dispersed at −15 e-folds per second. "
             "Clicks become falling chirps; tones stay tones, shifted slightly in time.", fontsize=8.8, color=INK2, va="top")
    fig.savefig(out, facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 0.0)
