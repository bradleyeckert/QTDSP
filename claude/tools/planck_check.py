#!/usr/bin/env python3
"""Numerical check of MATH.md section 9: the Fourier transform of an
exponential chirp exp(i e^s) has |F(-y)|^2 / |F(+y)|^2 = exp(-2 pi y), a
Boltzmann factor, and |F(y)|^2 = 2 pi / (y (1 - exp(-2 pi y))).
(y = frequency in units of the chirp rate.)  Needs numpy only."""
import numpy as np
# F(y) = int exp(i e^s) e^{-i y s} ds,  (i y) F(y) = int [i e^s exp(i e^s)] e^{-i y s} ds
ds=2e-5; s=np.arange(-45,10,ds)
w=np.ones_like(s); m=s>6; w[m]=np.cos(0.5*np.pi*(s[m]-6)/4)**2
d=1j*np.exp(s)*np.exp(1j*np.exp(s))*w
for y in (0.25,0.5,1.0):
    Fp=np.sum(d*np.exp(-1j*y*s))*ds/(1j*y)
    Fm=np.sum(d*np.exp(+1j*y*s))*ds/(-1j*y)
    th=lambda y: 2*np.pi/(y*(1-np.exp(-2*np.pi*y)))
    print(f"y={y}: |F(+y)|^2={abs(Fp)**2:.5f} (theory {th(y):.5f})  |F(-y)|^2={abs(Fm)**2:.6f} (theory {th(-y):.6f})  ratio={abs(Fm)**2/abs(Fp)**2:.6f}  exp(-2 pi y)={np.exp(-2*np.pi*y):.6f}")
