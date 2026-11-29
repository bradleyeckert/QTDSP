# claude/ — the demodulator, reworked

A second take on the QTDSP demodulator in `../sim`, built around one
observation: **an exponential chirp is an impulse that has passed through a
filter whose delay is logarithmic in frequency.** Finding chirps is therefore
*dedispersion*, and it can be done with one FFT of the record and a phase
factor per trial rate. No resampling, no interpolation, and the output comes
with a known noise distribution.

I call it the log-dispersion transform (LDT) here. Derivations are in
[MATH.md](MATH.md); this file is how to build it, what was measured, and
what is not yet known.

## What changed, in one table

| | original (`sim/`) | this folder |
|---|---|---|
| time warp | resample the data per block, per R | none; a phase `exp(i·2π·g(ν)/ω)` on the spectrum |
| integration | coherent within a block, powers summed across blocks | coherent across the whole chirp, or across `L` sub-bands (your choice) |
| band used | `0.184·(1−\|R\|) … 0.5` cycles/sample | anything; default 0.02 … 0.45 |
| noise assumption | none (pink noise tilts the output) | whitened; lines removed |
| output | accumulated power, arbitrary scale | power with a unit-exponential null: every cell has a p-value |
| time axis | referenced to a band edge, shifts with R | referenced to one frequency for all rates and both signs |
| rate grid | logarithmic in R | uniform in 1/ω, spacing derived from a loss budget |
| modulator | separate design, not invertible | the same kernel with the sign flipped; exact inverse |
| cost per trial rate | ~64 N-point FFTs per N input samples | one inverse FFT of the record |

## What was measured

All from `make test` on this machine; the full log is `results/test_log.txt`.

**Sensitivity.** Input SNR at which a chirp is found in half of the records,
with thresholds set for a 5% false-alarm rate per record and every method
given the true rate (`tb_vs_legacy`, 80–100 trials per point):

| setup | original | LDT, same band | LDT, whole chirp | LDT, L = 8 |
|---|---|---|---|---|
| N = 1024, R = −0.5 | −19.8 dB | −21.5 dB | −24.8 dB | −22.3 dB |
| N = 1024, R = −0.2 | −21.6 dB | −23.6 dB | −28.1 dB | −26.7 dB |
| N = 4096, R = −0.5 (the paper's setup) | −25.1 dB | −26.7 dB | −29.8 dB | −28.0 dB |

So 5 to 6.5 dB overall. About 2 dB of that is coherence; the rest is being
able to use the whole chirp. The original holds up well at large |R|, and
the paper's "20 dB below the noise at N = 4096" checks out (it detects every
time at −20 dB here).

**Speed.** 13× less CPU time per trial rate than the port of the original at
N = 1024 (1.4 ms against 20 ms for a 16 384-sample record), including the
record FFT that in a real scan is shared by all rates. Against that, full
coherence resolves rate 6× to 17× more finely, so a complete scan at `L = 1`
costs about the same as before; at `L = 8` it is several times cheaper.

**Calibration.** In white, pink, and brown-plus-tones noise the output power
has mean and variance within 1.5% of 1, and the fraction of cells beyond the
1%, 0.1% and 0.01% points is right (`tb_null`).

**Registration.** A chirp crossing the reference frequency at `t_c` peaks at
`t_c` to within 0.02 samples, for rates from ±10⁻⁴ to ±2·10⁻³ per sample
(`tb_dedisp`). The closed form for where the *original* puts its peak is
also derived and checked (`tb_legacy_timing`); see MATH.md §3 for the exact
fix to the slope in `sa_app.c`.

**The baseline is the real thing.** `tb_legacy_port` links the original
`sim/tools.c` and confirms the ported `compress()` is bit-identical on every
parameter set the demodulator uses.

## Build and run

Plain C11 and libm. No `<complex.h>`, so MSVC should work too, though only
gcc on Linux has been tried.

    make test        # build, run all 13 testbenches (~2 minutes, nearly all of it Monte Carlo)
    make quick       # skip the Monte-Carlo comparison (~10 s)
    build/tb_vs_legacy full     # adds the N = 4096 comparison (~3 minutes)

or with CMake: `cmake -B build && cmake --build build && ctest --test-dir build`.

`make` expects the original sources at `../sim` for one testbench (it is
skipped if they are missing; override with `make SIM=path`).

### Testbenches, by stage

| stage | testbench | what it establishes |
|---|---|---|
| 0 FFT | `tb_fft` | agrees with a direct DFT to a few 10⁻¹⁵; Parseval; round trip |
| 1 signals | `tb_synth` | chirp timing, energy, and the "pink"/"white" spectra of the paper, to 0.13% |
| 2 noise PSD | `tb_psd` | Welch estimator level; median survives a loud burst that drags the mean 5× |
| 3 kernel | `tb_kernel` | the stationary-phase spectrum of a chirp against the FFT of a real one |
| 4 dedispersion | `tb_dedisp` | peak position, height, width; 1 + d² in noise |
| 5 null statistics | `tb_null` | unit-exponential output in white, pink, brown + tones; padded records |
| 6 rate resolution | `tb_ambiguity` | loss at the recommended grid spacing; why `f_ref` is chosen as it is |
| 7 sub-bands | `tb_semicoherent` | what `L` costs on an ideal chirp and buys on an imperfect one |
| 8 modulator | `tb_roundtrip` | disperse then dedisperse is the identity to 10⁻¹⁵ |
| 8 modulator | `tb_audio` | the any-length all-pass against the single-FFT one (−104 dB), click → chirp, forward-then-undo (−140 dB), WAV read/write |
| baseline | `tb_legacy_port` | the port of `compress()` is bit-exact |
| baseline | `tb_legacy_timing` | closed form for the original's time registration |
| comparison | `tb_vs_legacy` | detection thresholds, speed, rate selectivity against the original |

### Scanning a recording

`ldt_scan` reads the same text format as `sa_app` and writes a BMP map
(rows = chirp rate, columns = time, colour = −log₁₀ p) and a CSV of
candidates.

    build/ldt_gen  -o demo.txt -n 131072 -s 1000 -c -0.5,40,0.164 -c 0.8,75,0.207 -c -1.2,100,0.254
    build/ldt_scan -i demo.txt -o demo -r 0.3 -R 1.5 -L 1 -k 20

That demo buries three chirps 15 to 19 dB below white noise. The scan
(1 284 trial rates, 1.7·10⁸ cells, 9.5 s) returns them at 39.997, 75.002
and 99.998 s with rates −0.5002, +0.8010 and −1.2028 e-folds/s and
−log₁₀ p of 11.0, 16.6 and 22.0. Twenty noise surrogates peak at 8.5 on
average and 9.6 at most. `results/demo_map.png` shows the map.

Useful options: `-u N` to give rates in the original's R units; `-L` to set
the number of sub-bands (default: the smallest that keeps the scan under 600
trial rates); `-t/-T` to zoom in time; `-k n` to scan `n` surrogates.

On the two files in `sim/bin`:

- `chirp.txt`: one candidate, R = −0.502 (for N = 1024) crossing 25.1 Hz at
  11.94 s. The file holds a noise-free R = −0.5 chirp that starts just above
  the top of the band, so the scan flags it as partly outside the record.
  With no noise in the file the p-value means nothing; the point is the rate
  and time.
- `noise.txt`: nothing, as it should be. The file is a random walk with
  uniformly distributed steps (spectrum slope −2.00), so it tests whether
  the whitening copes with strongly coloured noise. Strongest cell 7.2;
  five surrogates peaked at 7.5 on average and three of them beat it
  (`results/noise_scan.log`).

### The two versions side by side

`ldt_compare` runs the original ("original") and the transform ("extra
crispy") over one recording and one grid of rates, and puts both maps on the
same time axis; `tools/plot_compare.py` draws them.

    build/ldt_gen -o three.txt -n 65536 -s 1000 -z 7 -c -0.5859375,12,0.2515 -c -0.439453125,30,0.1780 -c -0.341796875,47,0.1260
    build/ldt_compare -i three.txt -o three -r -0.3 -R -0.7 -H 400
    T='-0.6,12000,R=-0.60 -0.45,30000,R=-0.45 -0.35,47000,R=-0.35'      # true rate, time, label
    python3 tools/plot_compare.py maps three results/compare_maps.png $T
    python3 tools/plot_compare.py zoom three results/compare_zoom.png $T
    build/ldt_compare -i ../sim/bin/chirp.txt -o psf -w 0 -r -0.44 -R -0.56 -H 241
    python3 tools/plot_compare.py psf psf results/compare_psf.png

Both maps are shown as −log₁₀ p. The transform's is exact; the original's
comes from a gamma fit to each row, which on noise alone is slightly
generous to it (1.3% of cells beyond its 1% point).

| chirp | original | extra crispy |
|---|---|---|
| R = −0.60, 15 dB below noise | 16.2 | 27.5 |
| R = −0.45, 18 dB below | 10.7 | 26.5 |
| R = −0.35, 21 dB below | 7.4 | 15.7 |
| largest value in a noise-only recording | 8.8 | 7.8 |

On the clean chirp in `sim/bin/chirp.txt` the half-power response is
0.0128 in R by 12 samples for the original and 0.0015 by 3 samples for the
transform (`results/compare_psf.png`).

### Running audio through the kernel

`ldt_disperse` applies the transform's all-pass kernel to a WAV file. Every
click becomes an exponential chirp, so audio comes out as a superposition of
chirps, one per input sample; `-u` with the same settings undoes it.

    python3 tools/make_audio_demo.py                       # writes demo_in.wav
    build/ldt_disperse -i demo_in.wav -o demo_down.wav -r -15
    build/ldt_disperse -i demo_down.wav -o demo_back.wav -r -15 -u
    python3 tools/plot_audio.py demo_in.wav demo_down.wav results/audio_demo.png 0.249

`-r` is the chirp rate in e-folds per second (negative sweeps downward).
Each frequency `f` is moved by `ln(f/f_ref)/rate` seconds and nothing else
changes; content outside the band (default 50 Hz to 0.45 × the sample rate)
is removed. At −15 e-folds/s a click becomes a 0.4 s falling sweep. A pure
tone stays a tone: this is the dispersion, not a time warp.
`results/audio_demo.png` shows the demo before and after.

Reads 8/16/24/32-bit PCM and 32/64-bit float WAV with any channel count;
24-bit and 64-bit input were not exercised. Writes 16-bit PCM, or 32-bit
float with `-p`.

## Reading the output honestly

- −log₁₀ p is for **one cell**. A scan looks at 10⁷ to 10⁹ cells, so noise
  alone reaches 7 to 9. `ldt_scan` prints that figure, and `-k` measures it
  directly by scanning Gaussian surrogates with the record's own spectrum.
  Only candidates clear of the surrogate maxima deserve attention.
- The null distribution assumes stationary Gaussian noise. Real recordings
  have bursts and artefacts (EEG especially). A click is a chirp of infinite
  rate, and it leaks into every finite rate as a slanted streak. Before
  believing a candidate, look at the raw data around it, and check that it
  focuses at one rate with the bow-tie shape of a real chirp.
- A whitened spectrum removes strong lines, but the estimate is made from
  the record itself. A chirp strong enough to dominate the spectrum
  suppresses itself somewhat; it is still found.

## Not done

- **Streaming.** The whole record is transformed at once. Overlap-save
  blocks of a few chirp lengths would make it run continuously and bound the
  memory; the kernel does not change.
- **Speed.** The FFT is a plain radix-2. Every trial rate is an independent
  inverse FFT, so this is as GPU-friendly as the original; FFTW or a GPU
  library drops in at `ldt_fft`.
- **Sub-band output grid.** All sub-bands share the output rate of the
  widest one, which wastes work at large `L`.
- **Rate drift** as a second search parameter (MATH.md §7).
- **Burst blanking** ahead of the FFT, for recordings with artefacts.
- **The parabolic model** of the paper. The same machinery applies with a
  different delay law (`±sqrt(ν/k)` instead of `ln ν`); not implemented.
- Only tested on synthetic data and the two files in `sim/bin`. No EEG.

## Layout

    src/ldt.h        the API, with units and conventions
    src/plan.c       whitening, weights, sub-bands, dedispersion, all-pass modulator
    src/fft.c  rng.c  synth.c  psd.c  io.c  wav.c
    src/legacy.c     port of the original pipeline, kept as the baseline
    tb/              one testbench per stage
    apps/            ldt_scan, ldt_gen, ldt_compare, ldt_disperse
    tools/           optional Python: the demo figure, a check of MATH.md §9
    results/         log of the test run and the demo outputs
