#!/usr/bin/env python3
"""Write demo_in.wav: three clicks, two tone bursts and a noise burst.
Input for the ldt_disperse example in the README.  Needs numpy and scipy."""
import numpy as np
from scipy.io import wavfile

fs = 44100
n = int(4.2 * fs)
t = np.arange(n) / fs
x = np.zeros(n)
for tc in (0.4, 0.9, 1.4):                       # clicks
    x[int(tc * fs)] = 0.9


def burst(f, t0, t1, a=0.4):
    m = (t >= t0) & (t < t1)
    w = np.zeros(n)
    w[m] = np.hanning(m.sum()) ** 0.25
    return a * w * np.sin(2 * np.pi * f * t)


x += burst(440, 2.0, 2.5) + burst(1760, 2.6, 3.1)
m = (t >= 3.5) & (t < 3.56)                      # noise burst
x[m] += 0.2 * np.random.default_rng(3).standard_normal(m.sum())
wavfile.write("demo_in.wav", fs, (np.clip(x, -0.98, 0.98) * 32767).astype(np.int16))
print("wrote demo_in.wav")
