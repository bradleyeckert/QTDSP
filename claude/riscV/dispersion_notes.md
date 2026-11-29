# Dispersion on a CH32H417: feasibility notes

Written 2026-11-28. These notes record a feasibility study, done on paper and
with desktop numerical checks, for running the all-pass dispersion kernel
(`ldt_disperse`) on a WCH CH32H417 microcontroller. **Nothing here has been
run on the MCU.** Each figure is marked *measured* (a numerical experiment on
the desktop, scripts in the appendix) or *estimated*.

## 1. What is being ported

The operation is the one in `apps/ldt_disperse.c`: an all-pass filter that
delays each frequency `f` by `ln(f/f_ref)/rate` seconds. A click becomes an
exponential chirp; audio becomes a superposition of chirps; running it with
the opposite sign undoes it.

In the frequency domain, with `ν` in cycles/sample and `D = fs/rate` samples
per e-fold:

    Y(ν) = X(ν) · T(ν) · exp(−i·2π·D·g(ν))        (forward)
    g(ν) = ν·ln(ν/ν_ref) − ν + ν_ref
    T(ν) = square root of a raised-cosine taper at the band edges, in ln ν

Undo uses `exp(+i…)`. Content outside the band `[f_lo, f_hi]` is removed.

The desktop implementation is `ldt_allpass` (one FFT, power-of-two length)
and `ldt_allpass_long` (overlap-save blocks) in `src/plan.c`, tested by
`tb/tb_audio.c`. It uses `double` throughout and separate work buffers; the
MCU version below is a different design, not yet written.

## 2. The target

| | | source |
|---|---|---|
| Fast core | QingKe V5F, up to 400 MHz | WCH datasheet V1.8 |
| Instruction set | RV32IMAFBC: single-precision float only, no doubles in hardware | WCH datasheet V1.8 |
| SRAM | 896 KB, including 128 KB ITCM and 256 KB DTCM | WCH datasheet V1.8 |
| Flash | 960 KB | WCH datasheet V1.8 |
| CoreMark | 5.73 per MHz | WCH / CNX Software |
| Second core | QingKe V3F, 144 to 160 MHz depending on the document | various |

No FFT benchmark for the V5F was found. The cycle cost below is borrowed
from other cores and is the weakest number in these notes.

## 3. Throughput (estimated)

Basis: tuned 1024-point single-precision complex FFTs take about 20 cycles
per radix-2 butterfly on comparable cores (547 µs on an STM32F429; 134 µs on
an 800 MHz Cortex-R5). For plain C on the V5F I allowed **20 to 40 cycles
per butterfly**.

Work per block of `Nb` real samples, using real FFTs (a complex FFT of
`Nb/2` plus a twist of `Nb/2` complex multiplies, each way) and one complex
multiply per in-band bin:

    butterflies per block ≈ 2·[(Nb/4)·log2(Nb/2) + Nb/2] + 0.45·Nb
    butterflies per input sample = that ÷ hop

| configuration | butterflies per sample | samples per second at 400 MHz |
|---|---|---|
| Nb = 65,536, hop ≈ 40,000 (44.1 kHz case) | ≈ 15 | 0.7 to 1.3 million |
| Nb = 16,384, hop = 4,096 | ≈ 32 | 310,000 to 625,000 |
| Nb = 8,192, hop = 1,024 | ≈ 60 | 167,000 to 333,000 |

For the detection scan (not the subject of these notes) the cost is about 16
butterflies per input sample per trial rate: 0.6 to 1.25 million
samples/s divided by the number of rates.

## 4. Single precision (measured)

On a 65,536-sample block, compared with the all-double result:

| arithmetic | error |
|---|---|
| data and FFTs in float32, phase table exact | −133 dB |
| forward then undo, all float32 | −130 dB |
| phase `D·g(ν)` computed in float32 | **−70 dB** |

For reference, 16-bit quantisation noise is −98 dB. So float32 is fine for
the data path, but the phase must not be computed in float: it reaches
thousands of cycles (2,697 in the test) and a 24-bit mantissa cannot hold
the fractional part. Compute it in 64-bit integers or take it from a table.

## 5. Phase table formats (measured)

One entry per in-band bin. For Nb = 65,536 at 44.1 kHz with a 100 Hz to
19.8 kHz band there are 29,343 bins; the count scales as about 0.45 × Nb.

| format | bytes per bin | size at Nb = 65,536 | error |
|---|---|---|---|
| cos, sin as float32 | 8 | 235 KB | −133 dB |
| cos, sin as int16 | 4 | 117 KB | −98 dB |
| phase as a 16-bit angle | 2 | 59 KB | −91 dB |
| phase as a 12-bit angle | 2 | 59 KB | −67 dB |
| `g(ν)` as a 32-bit fraction, phase = integer `D·g` | 4 | 117 KB | −118 dB |

- Fixed rate (audio effect): the 16-bit angle, with sin/cos looked up from
  the FFT's own twiddle table.
- Many rates (scanning): the 32-bit `g` table. It does not depend on the
  rate; the phase for any `D` is one 32×32→64-bit multiply per bin.
- The table can be built at start-up with software doubles or precomputed
  into flash.

## 6. Block size, guard and accuracy at 22.05 kHz (measured)

Overlap-save: a block of `Nb` samples yields `hop` good output samples; the
rest is the sweep length plus a guard at each end for the ringing of the
band-edge tapers. `guard = (Nb − hop − sweep)/2`. Rate −15 e-folds/s,
`f_ref` = 1 kHz, `f_hi` = 9.9 kHz, double precision, error against one long
FFT:

| band low edge | taper (nepers) | sweep (samples) | Nb | share kept | guard | error |
|---|---|---|---|---|---|---|
| 100 Hz | 0.1 | 6,758 | 32,768 | 50% | 4,813 | −78 dB |
| 100 Hz | 0.1 | 6,758 | 16,384 | 50% | 717 | −56 dB |
| 100 Hz | 0.1 | 6,758 | 16,384 | 25% | 2,765 | −68 dB |
| 100 Hz | 0.1 | 6,758 | 8,192 | 12.5% | 205 | −41 dB |
| 100 Hz | 0.5 | 6,758 | 32,768 | 50% | 4,813 | −91 dB |
| 100 Hz | 0.5 | 6,758 | 32,768 | 25% | 8,909 | −93 dB |
| 100 Hz | 0.5 | 6,758 | 16,384 | 50% | 717 | −71 dB |
| 100 Hz | 0.5 | 6,758 | 16,384 | 25% | 2,765 | **−81 dB** |
| 100 Hz | 0.5 | 6,758 | 16,384 | 12.5% | 3,789 | −82 dB |
| 100 Hz | 0.5 | 6,758 | 8,192 | 12.5% | 205 | −54 dB |
| 200 Hz | 0.5 | 5,739 | 32,768 | 50% | 5,322 | −95 dB |
| 200 Hz | 0.5 | 5,739 | 16,384 | 50% | 1,226 | **−83 dB** |
| 200 Hz | 0.5 | 5,739 | 16,384 | 25% | 3,274 | −86 dB |
| 200 Hz | 0.5 | 5,739 | 8,192 | 25% | 202 | −61 dB |
| 200 Hz | 0.5 | 5,739 | 8,192 | 12.5% | 714 | **−69 dB** |

Lessons:

- A 0.5-neper taper is worth 10 to 15 dB over the desktop default of 0.1 at
  these block sizes. The desktop default with its `8/(edge·f_lo)` guard
  needs million-sample blocks at audio rates and is not usable here.
- Beyond a guard of about 3,000 samples nothing more is gained; below about
  700 the error climbs quickly.
- `sweep = ln(f_hi/f_lo)/|rate|` seconds. The block must exceed it, so the
  low band edge and the rate set the floor. Everything scales as `1/|rate|`:
  −5 e-folds/s triples the block; 1 e-fold/s needs about 260,000 samples and
  does not fit.

## 7. RAM budget (estimated)

About 8 bytes per sample of block length, with these design choices:

| item | bytes per block sample |
|---|---|
| FFT work buffer, float32, real FFT done in place | 4 |
| input history, int16 | 2 |
| phase table, 16-bit angles (0.45 entries per sample) | ≈ 1 |
| quarter-wave sin/cos table, shared by FFT and phase lookup | ≈ 1 |
| output buffer, int16 | 2 × hop/Nb |

| Nb | RAM | note |
|---|---|---|
| 65,536 | 500 to 600 KB | the 44.1 kHz case; fits, barely |
| 32,768 | ≈ 270 KB | |
| 16,384 | ≈ 135 KB | recommended at 22.05 kHz |
| 8,192 | ≈ 65 KB | needs the 200 Hz low edge |

## 8. Recommended starting point at 22.05 kHz

- Band 100 Hz to 9.9 kHz, taper 0.5 nepers, `f_ref` 1 kHz, rate ±15 e-folds/s
  (a click becomes a 0.31 s sweep).
- Nb = 16,384, hop = 4,096: −81 dB (measured, double precision), about
  135 KB, about 14 to 28 times real time (estimated).
- Float32 data path, 16-bit phase angles, quarter-wave table.

## 9. Open questions and things not done

- Actual FPU and memory speed of the V5F. A 1024-point float FFT timed on
  the board would replace the 20 to 40 cycle guess.
- The float32 port itself: in-place real FFT, integer phase, int16 I/O. The
  accuracy table in section 6 was measured in double; section 4 suggests
  float32 will not change it, but the combination is untested.
- Slow rates at audio sample rates. Idea, untested: split the band into
  octaves and process the low ones at reduced sample rates. The top octave's
  sweep is only `ln 2/|rate|` seconds, so memory might fall several-fold.
  Keeping the bank alias-free while each band is dispersed is the hard part.
- A time-domain cascade of all-pass sections was considered and set aside:
  by a rough count it needs several hundred second-order sections, would be
  near the limit of real time, and cannot be undone causally.
- 24-bit and 64-bit-float WAV input in the desktop tool were never
  exercised (irrelevant to the MCU, noted for completeness).

## Sources

- WCH CH32H417/H416/H415 datasheet V1.8: https://atta.szlcsc.com/upload/public/pdf/source/20260518/A332D0233125C0DE3BEB32D7A2C6A50E.pdf
- WCH CH32H417 repository: https://github.com/openwch/ch32h417
- CNX Software on the CH32H417: https://www.cnx-software.com/2026/01/03/wch-ch32h417-dual-core-risc-v-mcu-offers-usb-3-0-500mb-s-uhsif-and-fast-ethernet-interfaces/
- STM32F429 FFT timing (ST community, citing AN4841): https://community.st.com/stm32-mcus-products-25/fft-performance-71410
- Cortex-R5 FFT timing (TI SPRACV1B): https://ti.com/document-viewer/lit/html/SPRACV1B/GUID-5B079FA1-7A95-4B62-BBB2-E450025858DF

## Appendix: the scripts behind the measured figures

Python with numpy and scipy. `scipy.fft` computes in single precision when
given float32 input, which is what stands in for the MCU's arithmetic.

### A. Single precision (section 4)

```python
import numpy as np, scipy.fft as sf
rng = np.random.default_rng(1)
N = 65536; fs = 44100.0; flo = 100/fs; fhi = 0.45; fref = 1000/fs; D = fs/-15
x = rng.standard_normal(N) * 0.1
k = np.arange(N//2 + 1); nu = k/N; band = (nu >= flo) & (nu <= fhi)
g = np.where(band, nu*np.log(np.maximum(nu, 1e-12)/fref) - nu + fref, 0.0)
cyc = D*g
H64 = np.where(band, np.exp(-2j*np.pi*(cyc - np.floor(cyc))), 0)
y64 = sf.irfft(sf.rfft(x)*H64, N)
db = lambda a, b: 20*np.log10(np.sqrt(np.mean((a - b)**2)/np.mean(b**2)))
x32 = x.astype(np.float32); H32 = H64.astype(np.complex64); X = sf.rfft(x32)
y32 = sf.irfft(X*H32, N)
print("float32 FFTs, exact phase table:", db(y32, y64))
c32 = np.float32(D)*g.astype(np.float32); c32 = c32 - np.floor(c32)
Hb = np.where(band, np.exp((-2j*np.pi*c32).astype(np.complex64)), 0).astype(np.complex64)
print("phase computed in float32:", db(sf.irfft(X*Hb, N), y64), "max cycles", np.abs(cyc).max())
z = sf.irfft(sf.rfft(y32)*np.conj(H32), N)
bp = sf.irfft(sf.rfft(x)*np.where(band, 1, 0), N)
print("float32 forward then undo:", db(z, bp))
```

### B. Phase table formats (section 5)

```python
import numpy as np, scipy.fft as sf
rng = np.random.default_rng(1)
N = 65536; fs = 44100.0; flo = 100/fs; fhi = 0.45; fref = 1000/fs; D = fs/-15
x = (rng.standard_normal(N)*0.1).astype(np.float32)
k = np.arange(N//2 + 1); nu = k/N; band = (nu >= flo) & (nu <= fhi)
g = np.where(band, nu*np.log(np.maximum(nu, 1e-12)/fref) - nu + fref, 0.0)
cyc = D*g; cyc -= np.floor(cyc)
H = np.where(band, np.exp(-2j*np.pi*cyc), 0); X = sf.rfft(x)
ref = sf.irfft(X*H.astype(np.complex64), N)
db = lambda a: 20*np.log10(np.sqrt(np.mean((a - ref)**2)/np.mean(ref**2)))
print("bins in band:", band.sum())
q = np.round(H.real*32767)/32767 + 1j*np.round(H.imag*32767)/32767
print("int16 cos/sin:", db(sf.irfft(X*q.astype(np.complex64), N)))
for bits in (16, 12):
    a = np.round(cyc*2**bits)/2**bits
    print(bits, "bit phase:", db(sf.irfft(X*np.where(band, np.exp(-2j*np.pi*a), 0).astype(np.complex64), N)))
gq = np.round((g - g.min())*2**32).astype(np.int64)      # 32-bit fraction; the offset is a constant phase
Dq = int(round(abs(D)*2**8))                             # D with 8 fractional bits
ph = np.array([(-(int(v)*Dq) >> 8) & 0xFFFFFFFF for v in gq], dtype=np.float64)/2**32
Hq = np.where(band, np.exp(-2j*np.pi*ph), 0)
c = np.vdot(H[band], Hq[band]); Hq = Hq*np.conj(c/abs(c)) # remove that constant before comparing
print("32-bit g table, integer D*g:", db(sf.irfft(X*Hq.astype(np.complex64), N)))
```

### C. Block size and guard at 22.05 kHz (section 6)

```python
import numpy as np, scipy.fft as sf
fs = 22050.0; fq = 1000/fs; fhi = 0.45; rate = -15.0; D = fs/rate

def kernel(N, flo, edge):
    k = np.arange(N//2 + 1); nu = np.maximum(k/N, 1e-12); band = (nu >= flo) & (nu <= fhi)
    a = np.log(nu/flo); b = np.log(fhi/nu); t = np.ones_like(nu)
    if edge > 0:
        t = np.where((a >= 0) & (a < edge), np.sin(.5*np.pi*a/edge)**2, t)
        t = np.where((b >= 0) & (b < edge), t*np.sin(.5*np.pi*b/edge)**2, t)
    c = D*(nu*np.log(nu/fq) - nu + fq)
    return np.where(band, np.sqrt(t)*np.exp(-2j*np.pi*(c - np.floor(c))), 0)

rng = np.random.default_rng(2); L = 1 << 18
x = np.zeros(L); x[L//4:3*L//4] = rng.standard_normal(L//2)
for flo_hz, edge in ((100, 0.1), (100, 0.5), (200, 0.5)):
    flo = flo_hz/fs
    ref = sf.irfft(sf.rfft(x)*kernel(L, flo, edge), L)
    early = D*np.log(fhi/fq); late = D*np.log(flo/fq)     # rate < 0: highs early, lows late
    sweep = late - early
    for Nb in (32768, 16384, 8192):
        H = kernel(Nb, flo, edge)
        for frac in (0.5, 0.25, 0.125):                   # share of the block kept as output
            hop = int(Nb*frac); guard = (Nb - hop - sweep)/2
            if guard < 32:
                continue
            lead = int(np.ceil(late + guard)); y = np.zeros(L)
            for o in range(0, L, hop):
                idx = np.arange(o - lead, o - lead + Nb)
                xb = np.where((idx >= 0) & (idx < L), x[np.clip(idx, 0, L - 1)], 0.0)
                yb = sf.irfft(sf.rfft(xb)*H, Nb); n = min(hop, L - o); y[o:o+n] = yb[lead:lead+n]
            err = 20*np.log10(np.sqrt(np.mean((y - ref)**2)/np.mean(ref**2)))
            print(flo_hz, edge, round(sweep), Nb, frac, round(guard), round(err))
```
