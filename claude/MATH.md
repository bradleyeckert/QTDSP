# The math, reworked

Notation: time `t` in samples, frequency `ν` in cycles/sample, chirp rate `ω`
in e-folds of frequency per sample, `D = 1/ω` (samples per e-fold). The
original code's `R` is `ω·N`, where `N` is its FFT length. Every numbered
claim below is checked by a testbench, named in brackets.

## 1. The signal model has one free parameter per chirp

The paper's test signal is `sin(k·e^{ωt})`. Its instantaneous frequency is
`f(t) = f_ref·e^{ω(t − t_c)}`, where `t_c` is the moment it passes some
reference frequency `f_ref`.

Shifting the chirp in time by `s` multiplies `k` by `e^{−ωs}`. So for a given
`ω`, "a chirp with a different `k`" and "the same chirp, earlier or later" are
the same thing. Apart from amplitude and phase, a chirp of rate `ω` is fully
described by one number: *when* it arrives. That is why the right output for
each `ω` is a time series of pulses, which is what the original `V` buffer
already is.

It also means the family of chirps at one rate is closed under time shifts,
and any linear operation that is closed under time shifts is a filter.

## 2. An exponential chirp is an impulse that went through a dispersive filter

Take the Fourier transform of the chirp by stationary phase. At frequency `ν`
the only contribution comes from the instant the chirp passes `ν`, namely
`t_c + D·ln(ν/f_ref)`. The result, for `ν > 0`:

    X(ν) = A(ν) / (2·sqrt(|ω|·ν)) · exp(−i·2π·D·g(ν)) · exp(−i·2π·ν·t_c) · e^{i(φ0 ± π/4)}

    g(ν) = ν·ln(ν/f_ref) − ν + f_ref

`A(ν)` is the chirp's amplitude while it is at frequency `ν`; the sign of the
`π/4` is the sign of `ω`. [`tb_kernel`: matches the FFT of a sample-by-sample
chirp to 0.9990–0.9998 for 40 or more cycles per e-fold, phase constant
included; still 0.976 at one cycle per e-fold.]

Read it as three factors:

- `exp(−i·2π·ν·t_c)` is an impulse at `t_c`.
- `exp(−i·2π·D·g(ν))` is an **all-pass filter with group delay
  `D·ln(ν/f_ref)`**: every frequency is delayed in proportion to its logarithm.
- `A(ν)/sqrt(|ω|ν)` is a gentle spectral tilt.

So "a superposition of exponential chirps" is exactly "a train of impulses
seen through a medium whose delay is logarithmic in frequency". Undoing a
frequency-dependent delay to recover impulses is called **dedispersion**. It
is the daily business of pulsar and fast-radio-burst astronomy, where the
delay law is `ν⁻²` instead of `ln ν` and the search parameter is called the
dispersion measure. Their rate-versus-time candidate plots are the same
object as the R-versus-time image here, bow-tie shapes and all.

Two consequences the paper states are confirmed and made quantitative:

- A constant-amplitude chirp has power spectrum `a²/(4|ω|ν)`: pink.
- An amplitude growing as `sqrt(f)` gives a flat spectrum: white. That
  `sqrt` is the Jacobian of the time warp `τ = e^{ωt}`. The amplitude
  compensation in the original input warp plays this role, though its
  exponent differs between the two apps (`−λ/2` per output sample in
  `sim_app.c`, `λ` in `sa_app.c`).

[`tb_synth`: slopes −1.0004 and −0.0004, absolute level within 0.13%.]

## 3. What the original algorithm computes, in these terms

| original step | what it does |
|---|---|
| input warp (`compress`, exponential pitch) | removes the dispersion *within one block* of about `M ≈ N…2N` samples, so the chirp becomes a tone |
| Hann + FFT, magnitude squared | measures that tone's power; phase is discarded |
| output warp to log frequency | converts "tone frequency" to "arrival time", since `ln f` is linear in time for a chirp |
| staggered accumulation in `V` | adds the powers of successive blocks along the chirp's track |

That is *incoherent* dedispersion with a locally coherent front end. Three
things follow.

**Why accumulating vectors "didn't work in simulation".** Between one block
and the next, the tone's phase advances by the dispersion phase
`2π·D·g(ν)` evaluated at a different `ν`. It is deterministic but it is not
constant, so the vectors rotate against each other. Multiply each frequency
by `exp(+i·2π·D·g(ν))` first and they line up. That factor is the whole of
section 4.

**The band it can use.** The log-frequency warp keeps one e-fold below
Nyquist, and each block reaches a further factor `(1 − |R|)` down, so the
original draws on `0.184·(1−|R|) … 0.5` cycles/sample no matter how far the
chirp actually extends.

**The slope in the image (the README's "To Do").** Following the indexing in
`sa_app.c`, with `t0` the time the chirp passes Nyquist:

    R < 0:  peak at output sample  (N/2 − 2) + (H_V/H_X)·t0
    R > 0:  peak at output sample              (H_V/H_X)·(t0 − M(R))

Down-chirps are registered to the moment they *leave* the analysed band
(`≈ N/|R|` samples after `t0`), up-chirps to `t0 − M(R)`. Both offsets
depend on `R`, hence the slope. The exact correction is to subtract
`(N/2 − 2)·H_X/H_V` input samples from each `R < 0` row and add `M(R)` to
each `R > 0` row. [`tb_legacy_timing`: both formulas hold to within one
output sample at six values of R.]

One portability note found while porting: `compress()` does
`idfx1 += round(pitch)` with a `uint32_t` on the left. After 256 input
samples the sum exceeds 2³² and the double-to-unsigned conversion is
undefined behaviour. x86 happens to wrap, which is what the algorithm needs;
ARM saturates instead. The port does the addition in `uint32_t`.

## 4. The log-dispersion transform

No resampling. One FFT of the record, then for each trial rate:

    z_D(t) = Σ_k  X̃_k · w_k · exp(+i·2π·D·g(ν_k)) · exp(+i·2π·ν_k·t)

    X̃_k = X_k / sqrt(N·S_k)          whitened spectrum (S = noise PSD)
    w_k² ∝ ν_k^{−β} / S_k,  Σ w_k² = 1  matched-filter weights

`β` is the chirp's assumed spectral tilt (1 for constant amplitude). The
weights are the usual "signal power over noise power"; for a pink chirp in
pink noise they come out flat.

This is the maximum-likelihood detector for a chirp of known shape and
unknown amplitude, phase and arrival time in Gaussian noise. With those
normalisations, noise alone gives `|z|²` a **unit exponential distribution**,
whatever the noise colour:

    P(|z|² > x) = e^{−x}

so every cell of the output has a p-value. [`tb_null`: mean and variance
within 1.5% of 1 and tail probabilities correct down to 10⁻⁴, for white,
pink, and brown noise with two tones 30 dB above it; 3 million cells each.]

A chirp crossing `f_ref` at `t_c` gives a peak at `t_c`, the same formula
for both signs of `ω`. [`tb_dedisp`: within 0.02 samples for `ω` from
±10⁻⁴ to ±2·10⁻³.] Chirps lasting 1 557 to 31 135 samples all compress to
the same 2.5-sample pulse.

Whitening details that turned out to matter:

- The PSD is estimated from the same FFT that is being whitened (median over
  blocks of bins), not from a separate Welch estimate. A tone sitting exactly
  on a Welch bin leaks nothing into its Welch neighbours but plenty into the
  long FFT's; the first attempt, with Welch, failed the tone test badly.
- Bins far above their neighbourhood are spectral lines and are zeroed. A
  chirp never concentrates enough power in one bin to be affected.
- The record's ends are faded in over `whiten_seg/2` samples so lines do not
  smear across the band.

## 5. Sensitivity

For a constant-amplitude chirp of amplitude `a` in white noise of variance
`σ²`, the expected peak is `1 + d²` with

    d² = a²·ln(f_hi/f_lo) / (4·|ω|·σ²)  =  (input SNR) × (chirp duration in samples) / 2

[`tb_dedisp`: 25.47 measured against 26.00 ± 0.36 at −20.8 dB input SNR; a
processing gain of 34.8 dB over a 6 227-sample chirp.]

Measured against the original, each method given the true rate and a 5%
false-alarm rate per record [`tb_vs_legacy`]:

| | R = −0.5 | R = −0.2 |
|---|---|---|
| original, 50% detection at | −19.8 dB | −21.6 dB |
| LDT restricted to the original's band | −21.5 dB | −23.6 dB |
| LDT on the whole chirp (0.02–0.45) | −24.8 dB | −28.1 dB |
| LDT, 8 sub-bands | −22.3 dB | −26.7 dB |

About 2 dB comes from coherence within the same band and 3 to 4.5 dB from
being free to use the whole chirp. The original is already a good detector
at large |R|; the gap widens as |R| falls because more of the chirp lies
outside any one block.

## 6. How finely to search the rate

A trial dispersion off by `δ` leaves a phase error `2π·δ·g(ν)`. To second
order the peak drops by the factor

    1 − (2π·δ)²·σ_g²,    σ_g² = weighted variance of g(ν) after removing its best linear fit in ν

(the linear part of `g` is only a time shift). So trial values should be
spaced **uniformly in `D = 1/ω`**, not logarithmically in `R` as `sa_app.c`
does, with step `2·sqrt(loss)/(2π·σ_g)`. [`tb_ambiguity`: designed for 1 dB,
measured 0.79–0.88 dB.] For the default band that is 4.1 samples per e-fold:
824 trial rates to cover R = 0.4…0.6 at N = 4096.

**Choosing `f_ref`.** `g` contains `f_ref` only through a term linear in `ν`,
so changing `f_ref` slides the time axis by `D·ln(f_ref'/f_ref)`. There is
one choice that makes the cross term between rate error and time error
vanish, so that a slightly wrong rate widens the peak without moving it:

    ln f_ref = Cov_w(ν·ln ν, ν) / Var_w(ν) − 1

For the default band in white noise that is 0.162 cycles/sample. Referencing
to a band edge instead tilts the ridge by `ln(f_edge/f_ref)` samples per unit
of `D`: +1.02 at the top, −2.09 at the bottom. [`tb_ambiguity`: measured
+1.03, −2.08.] The original references to band edges, which is the same
slope seen from another angle.

Far from the peak the response is not a blob but two arms (the bow-tie),
because a rate error `δ` smears the pulse over `δ·ln(f_hi/f_lo)` samples.
With `1/ν` weights the low-frequency arm is the brighter one.

## 7. Trading sensitivity for robustness: sub-bands

Full coherence assumes the chirp is one phase-continuous exponential for its
entire life. To relax that, split the band into `L` sub-bands of equal
expected signal energy, dedisperse each coherently, and add the powers:

    P(t) = Σ_j |z_j(t)|²     ~  Gamma(L, 1) under noise

`L = 1` is section 4. Large `L` is the original algorithm's structure with
the same calibrated statistics. The rate resolution relaxes roughly in
proportion to `L` (3.4×, 13×, 53× for L = 4, 16, 64), so fewer trial rates
are needed.

Measured mean significance `−log₁₀ p` at the chirp, input SNR −18.9 dB
[`tb_semicoherent`]:

| | L=1 | L=4 | L=16 | L=64 |
|---|---|---|---|---|
| noise only (floor of the search) | 3.3 | 2.7 | 2.2 | 1.6 |
| ideal chirp | 15.4 | 13.4 | 8.8 | 4.8 |
| phase wandering 0.06 rad/√sample | 7.4 | 8.3 | 7.9 | 5.1 |
| rate drifting (ln f slightly parabolic) | 6.2 | 7.1 | 9.3 | 5.3 |
| trial rate wrong by 1% | 5.2 | 6.5 | 7.4 | 4.8 |

The paper's observation that in EEG "the warp factor is not constant" is the
rate-drift row. If that is the regime of interest, `L` around 16 is the
setting to use, and a second search parameter (the drift) is the principled
extension: `g(ν)` simply gains another term.

## 8. Modulation is the same kernel run backwards

Because the kernel is all-pass, it is unitary on the band. Dispersing with
`exp(−i·2π·D·g)` and dedispersing with `exp(+i·2π·D·g)` are exact inverses.
[`tb_roundtrip`: symbols → chirps → symbols with relative error 10⁻¹⁵;
energy preserved to 10⁻¹⁴; a dispersed impulse equals the sample-by-sample
chirp of `synth.c` with correlation 1.00000.] On the wire a train of 12
impulses has a crest factor of 3.9, against 57 for the impulses themselves:
it looks like noise.

## 9. Two things worth knowing about the model itself

**A dense superposition of chirps is undetectable in principle.** If chirps
arrive at random times, their sum is shot noise passed through an all-pass
filter. When the arrival rate is much higher than the bandwidth, the central
limit theorem makes the sum a stationary Gaussian process, and such a process
is completely described by its power spectrum. A pink spectrum made of
exponential chirps is then *statistically identical* to any other pink
Gaussian noise; no algorithm can tell them apart. Detection is possible only
if chirps are sparse enough (fewer than about one per compressed pulse width
per rate) to leave non-Gaussian structure. "1/f noise is a superposition of
chirps" is therefore consistent with the data but not testable by itself; "a
few strong chirps stand out" is testable, and is what the transform tests.

**The exponential map between two time variables is the mathematics of
horizons.** The relation `τ ∝ e^{εt}` is exactly:

- proper time versus conformal time in an exponentially expanding (de
  Sitter) universe, `η = −e^{−Ht}/H`; a wave of fixed conformal frequency is
  an exponential chirp in proper time, with `ε` the Hubble rate;
- an accelerated observer's time versus inertial light-cone time
  (Rindler coordinates), and Kruskal versus Schwarzschild time at a black
  hole; `ε` is the acceleration or surface gravity;
- Milne's two time scales (1930s), `τ = t0·ln(t/t0) + t0`, a direct
  historical precedent for "two times related by a logarithm".

In those settings the Fourier transform of an exponential chirp is the
central calculation, and its exact form is a Gamma function:

    ∫ exp(i·e^{ωt})·e^{−iΩt} dt = (1/ω)·Γ(−iΩ/ω)·e^{πΩ/(2ω)}

    |F(Ω)|² = (2π/ωΩ) / (1 − e^{−2πΩ/ω})

For `Ω ≫ ω` this is the pink `1/Ω` spectrum of section 2. The leakage into
*negative* frequencies is

    |F(−Ω)|² / |F(+Ω)|² = e^{−2πΩ/ω}

a Boltzmann factor with temperature `kT = ħω/2π`, the Unruh/Hawking formula
with `ω` in place of acceleration. [`tools/planck_check.py`: the ratio agrees
with `e^{−2πy}` to five digits by direct numerical integration.] This is an
identity about chirps, not evidence about consciousness; but it does mean the
"warp factor" has a natural reading as a temperature, and that there is a
large, rigorous literature whose central object is the paper's equation 1.

## 10. Names

"Quantum time" invites the objection that nothing here is quantised. Options
that say what the mathematics is:

- for `τ`: **conformal time** (the cosmology term, and an exact match),
  or simply **log-time / exponential time**; Milne's "τ-time and t-time";
- for `ω`: **chirp rate**, in e-folds per second (the paper's "e/s" is fine),
  or by analogy **dispersion** for `1/ω`;
- for the method: **log-dispersion transform**, or **exponential-chirp
  dedispersion**. "Exponential Chirp Transform" is already taken by Bonmassar
  and Schwartz's image transform, which the paper cites.
