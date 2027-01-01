<div align="center">
<h1><code>SinglePulseSearch.jl</code></h1>
<h4><i>Single pulse search, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

Some sources, such as rotating radio transients (or RRATs) and fast radio bursts (or FRBs), are easier to find by their individual pulses than by their periodicity; many of them do not seem to have one at all. A **single pulse search** looks for such pulses in a dedispersed time series by **matched filtering**: the time series is convolved with boxcars of many widths, and a pulse stands out the most in the boxcar closest to its own width ([**Cordes & McLaughlin 2003**][paper]). This package implements the search in pure Julia. It is a port of [**`PRESTO`**][presto]'s `single_pulse_search.py`, and finds the same candidates, except for the [differences](#differences-from-presto) listed below.

Install it by typing and running:

```bash
] add SinglePulseSearch
```

in the Julia REPL. Until this package and [**`TimeDomainRadioData.jl`**][tdd], which it depends on, are registered, install both from GitHub instead, with a single command:

```bash
] dev https://github.com/astrogewgaw/TimeDomainRadioData.jl https://github.com/astrogewgaw/SinglePulseSearch.jl
```

## Usage

```julia
using SinglePulseSearch

# x: a dedispersed time series, sampled every δt seconds.
# X: an nsamples × ndms matrix, with each column the time series at one of the DMs in dms.

cands = single_pulse_search(x, δt; dm = 56.8)   # one time series
cands = single_pulse_search(X, δt, dms)         # many DMs, in parallel
cands = single_pulse_search(xs, δt, dms)        # the same, for a vector of time series

for c in cands
    println("DM = $(c.dm), S/N = $(c.sigma), t = $(c.time) s, width = $(c.downfact) samples")
end
```

Each `SinglePulseCandidate` has the columns of a `PRESTO` `.singlepulse` file: `dm`, `sigma`, `time` (in seconds), `sample` (which starts from **zero**, so `time == sample * δt`) and `downfact` (the width of the boxcar, in samples). The DMs are shared between threads, so start Julia with several of them (e.g. `julia -t 4`) to speed up the search.

A `TimeSeries` or a `DMTransform` from [**`TimeDomainRadioData.jl`**][tdd] carries its own sampling time and DMs. So the output of the [**`Dedispersion.jl`**][dedispersion] packages, or a `.dat` file read by [**`PRESTOFiles.jl`**][prestofiles], can be searched directly:

```julia
using PRESTOFiles, SinglePulseSearch, TimeDomainRadioData

cands = single_pulse_search(loaddat(TimeSeries, "obs.dat"))
```

## Options

Every form takes these keywords:

| Keyword       | `PRESTO`         | Default   | Meaning                                                                       |
|:------------- |:---------------- |:--------- |:----------------------------------------------------------------------------- |
| `threshold`   | `-t`             | `5.0`     | The lowest S/N of a candidate.                                                |
| `maxwidth`    | `-m`             | `0.0`     | The widest boxcar, in seconds. `0` means up to 30 samples.                    |
| `detrendfact` | `-d`             | `1`       | The length of a block, in units of 1000 samples: 1, 2, 4, 8, 16 or 32.        |
| `fast`        | `-f`             | `false`   | Subtract the median of each block, instead of a linear fit.                   |
| `badblocks`   | `-b` (turns off) | `true`    | Ignore blocks with unusual noise.                                             |
| `offregions`  | `.inf` breaks    | `nothing` | The padded parts of the data, as `(last good, next good)` samples, from zero. |

All but `offregions` can also be bundled into a `SearchConfig`, and passed after the other arguments, as in `single_pulse_search(x, δt, SearchConfig(; threshold = 6.0))`. Some things to keep in mind:

- **Wide pulses.** The widest boxcar has 300 samples, whatever the value of `maxwidth`, so downsample the data first to search for wider pulses. Detrending also removes part of a pulse that is not much shorter than a block, so use a larger `detrendfact` (e.g. `8`) along with a large `maxwidth`.
- **Bright, wide pulses.** A pulse that is both bright and wide can make its own block look bad, and is then lost along with it. In our simulations, this happened to 15% or more of the pulses with an S/N of 15 and a width of 30 samples. Use `badblocks = false` if this matters.
- **Invalid samples.** Data with `NaN` or infinite samples throws an `ArgumentError`, so replace them first.

## How it works

1. The time series is split into blocks, and a linear fit is subtracted from each. The noise $\sigma$ of each block is estimated from the central 95% of its values.
2. Blocks that are constant, or have almost no noise, are ignored. With `badblocks`, so are those whose $\sigma$ is more than 4 standard deviations away from that of a typical block. Every other block is divided by its $\sigma$.
3. The time series is convolved with boxcars of $w =$ 2, 3, 4, 6, 9, 14, 20, 30, 45, 70, 100, 150, 220 and 300 samples, up to `maxwidth`, via FFTs of overlapping chunks. Each boxcar has a height of $1 / \sqrt{w}$, so that the noise stays at unit variance and the output is the S/N itself:

$$\mathrm{S/N} = \frac{1}{\sigma \sqrt{w}} \sum _{i = 1} ^{w} x _{i}.$$

4. Of all the samples above the threshold, only the brightest among its neighbours is kept, first for each width and then across widths. Candidates that touch padded data are dropped.

## Differences from `PRESTO`

The tests compare the candidates with those from `PRESTO`'s own script. The differences are:

- There is no file input/output, no command-line interface, and no plotting.
- Bad blocks are only looked for when there are at least 50 blocks that are not constant. With fewer, `PRESTO` often ignores good blocks: with 10 blocks of pure noise, it ignores about 40% of them.
- Constant blocks, such as padding, do not count when finding the noise of a typical block. In `PRESTO`, when they make up more than half of the data, every good block is ignored.
- Chunks overlap by 200 samples on each side, instead of 96. In `PRESTO`, boxcars of 220 and 300 samples wrap around the ends of a chunk, so a bright pulse near one end can produce a false candidate near the other.
- Data with `NaN` or infinite samples is rejected.
- Near padded data, half the width of a boxcar is rounded down, as in the original Python 2 script.
- Since December 2026 ([#287][pr287]), `PRESTO` keeps a block whose noise is normal once its brightest pulse is left out. This is not implemented here yet.

</div>

[gitmoji]: https://gitmoji.dev
[paper]: https://doi.org/10.1086/378231
[presto]: https://github.com/scottransom/presto
[pr287]: https://github.com/scottransom/presto/pull/287
[tdd]: https://github.com/astrogewgaw/TimeDomainRadioData.jl
[dedispersion]: https://github.com/astrogewgaw/Dedispersion.jl
[prestofiles]: https://github.com/astrogewgaw/PRESTOFiles.jl
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/SinglePulseSearch.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/SinglePulseSearch.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/SinglePulseSearch.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/SinglePulseSearch.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/SinglePulseSearch.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/SinglePulseSearch.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
