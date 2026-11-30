# SinglePulseSearch

Matched-filter search for single pulses in dedispersed time series, as described by
[Cordes & McLaughlin (2003, ApJ 596, 1142)](https://hosting.astro.cornell.edu/~shami/psrintro/papers/Cordes_2003_ApJ_596_1142.pdf).
The numerics follow PRESTO's
[`single_pulse_search.py`](https://github.com/scottransom/presto/blob/master/bin/single_pulse_search.py),
so the same samples give the same candidates.

## Usage

```julia
using SinglePulseSearch

dt = 64e-6                         # sampling time (s)
x = randn(Float32, 2^20)           # a dedispersed time series
cands = single_pulse_search(x, dt; dm=56.8, threshold=5.0)

for c in cands
    println(c.dm, " ", c.sigma, " ", c.time, " ", c.sample, " ", c.downfact)
end
```

Many DM trials, split across threads (start Julia with `-t N`):

```julia
dms = 0:0.5:100
series = [dedisperse(data, dm) for dm in dms]   # your own dedispersion
cands = single_pulse_search(series, dt, dms; maxwidth=0.01)
# or a matrix with one column per DM:
cands = single_pulse_search(X, dt, dms)
```

Each `SinglePulseCandidate` has the columns of a PRESTO `.singlepulse` file: `dm`, `sigma`,
`time` (s), `sample` (zero-based, so `time == sample * dt`) and `downfact` (boxcar width).

## Options

| Keyword       | PRESTO flag | Default | Meaning                                                   |
|---------------|-------------|---------|-----------------------------------------------------------|
| `threshold`   | `-t`        | `5.0`   | Significance threshold (σ)                                |
| `maxwidth`    | `-m`        | `0.0`   | Widest boxcar in seconds; `0` means up to 30 samples      |
| `detrendfact` | `-d`        | `1`     | Detrending block length is `detrendfact × 1000` samples   |
| `fast`        | `-f`        | `false` | Subtract block medians instead of linear fits             |
| `badblocks`   | `-b` (off)  | `true`  | Flag and zero blocks with unusual variance                |
| `offregions`  | `.inf` breaks | none  | `(off, on)` zero-based sample pairs around padded data    |

The options can also be bundled as `SearchConfig(; ...)` and passed positionally.

## Algorithm

1. Split the series into blocks of `detrendfact × 1000` samples (the last block takes the
   remainder), remove a linear fit (or the median) from each, and estimate each block's σ
   from the 95% central values.
2. Flag dead blocks (σ ≈ 0) and, optionally, blocks whose σ is more than 4 spreads from the
   typical value. Normalise every block to unit σ and zero the flagged ones.
3. In overlapping chunks of 8000 samples, threshold the raw series and its convolutions with
   boxcars of 2, 3, 4, 6, 9, 14, 20, 30, … samples scaled by `1/√width` (FFT convolution).
4. Keep only the strongest detection among neighbours, first within each width and then
   across widths, and drop candidates that touch padded data.

## Differences from PRESTO

- No file input or output and no plotting: the package works on in-memory arrays.
- Candidates near padded regions are pruned with integer half-widths (`downfact ÷ 2`), as in
  the original Python 2 script. Under Python 3 the script uses float division there.
- Linear detrending is done in double precision.

Behaviour inherited from PRESTO that is worth knowing:

- A very bright pulse can raise its block's σ enough for the block to be flagged as bad,
  and then the pulse is lost. Use `badblocks=false` if this matters.
- The spread of block σ values is estimated from a cut that is two places narrower than the
  largest gap above the middle. With few blocks (tens) this sometimes flags good blocks; with
  hundreds of blocks or more it rarely does.
