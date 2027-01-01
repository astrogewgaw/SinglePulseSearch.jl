"""
Boxcar widths (in samples) tried by PRESTO's `single_pulse_search.py`.
"""
const DEFAULT_DOWNFACTS = (2, 3, 4, 6, 9, 14, 20, 30, 45, 70, 100, 150, 220, 300)

"""
Largest boxcar width (in samples) searched when `maxwidth` is not set.
"""
const MAX_DOWNFACT = 30

"""
Fewest live blocks for which blocks with unusual variance are flagged. With fewer, the
spread of the block σ values is estimated so poorly that good blocks are often flagged.
"""
const MIN_BADBLOCKS = 50

const VALID_DETRENDFACTS = (1, 2, 4, 8, 16, 32)

"""
    SinglePulseCandidate

A single-pulse detection, equivalent to one row of a PRESTO `.singlepulse` file.

# Fields
- `dm::Float64`: dispersion measure of the searched time series.
- `sigma::Float64`: detection significance, `Σ(signal) / (σ √downfact)`.
- `time::Float64`: time of the pulse in seconds, `sample * dt`.
- `sample::Int`: **zero-based** sample index (as in PRESTO), so `time == sample * dt`.
- `downfact::Int`: width in samples of the boxcar that gave the detection.
"""
struct SinglePulseCandidate
    dm::Float64
    sigma::Float64
    time::Float64
    sample::Int
    downfact::Int
end

"""
    SearchConfig(; threshold=5.0, maxwidth=0.0, detrendfact=1, fast=false, badblocks=true)

Parameters of the search. They correspond to the options of PRESTO's
`single_pulse_search.py`:

- `threshold` (`-t`): significance threshold (σ) for candidates.
- `maxwidth` (`-m`): largest boxcar width to try, in seconds. `0` means up to
  $(MAX_DOWNFACT) samples. No boxcar is wider than $(last(DEFAULT_DOWNFACTS)) samples.
- `detrendfact` (`-d`): detrending block length is `detrendfact * 1000` samples.
  Must be one of $(VALID_DETRENDFACTS).
- `fast` (`-f`): subtract each block's median instead of a linear fit.
- `badblocks` (inverse of `-b`): flag and zero blocks with unusual variance. Needs at
  least $(MIN_BADBLOCKS) blocks that are not constant, and is skipped with fewer.
"""
struct SearchConfig
    threshold::Float64
    maxwidth::Float64
    detrendfact::Int
    fast::Bool
    badblocks::Bool

    function SearchConfig(threshold, maxwidth, detrendfact, fast, badblocks)
        isfinite(threshold) ||
            throw(ArgumentError("threshold must be finite, got $threshold"))
        (isfinite(maxwidth) && maxwidth >= 0) || throw(
            ArgumentError(
                "maxwidth must be a finite non-negative number, got $maxwidth"
            ),
        )
        detrendfact in VALID_DETRENDFACTS || throw(
            ArgumentError(
                "detrendfact must be one of $(VALID_DETRENDFACTS), got $detrendfact",
            ),
        )
        return new(threshold, maxwidth, detrendfact, fast, badblocks)
    end
end

function SearchConfig(;
        threshold::Real = 5.0,
        maxwidth::Real = 0.0,
        detrendfact::Integer = 1,
        fast::Bool = false,
        badblocks::Bool = true,
    )
    return SearchConfig(threshold, maxwidth, detrendfact, fast, badblocks)
end

"""
    SearchGeometry

Chunk and block lengths derived from a [`SearchConfig`](@ref), following PRESTO, except
that `fftlen` is 8400 rather than 8192 for chunks of 8000 samples. The overlap must be at
least half the widest boxcar (150 samples), or the convolution wraps around the chunk.
"""
struct SearchGeometry
    detrendlen::Int
    chunklen::Int
    fftlen::Int
    overlap::Int
end

function SearchGeometry(cfg::SearchConfig)
    detrendlen = cfg.detrendfact * 1000
    chunklen = 8000
    fftlen = 8400
    if detrendlen > chunklen
        chunklen = detrendlen
        fftlen = nextpow(2, chunklen)
    end
    overlap = (fftlen - chunklen) ÷ 2
    return SearchGeometry(detrendlen, chunklen, fftlen, overlap)
end

"""
    select_downfacts(dt, maxwidth)

Boxcar widths (in samples) to search for sampling time `dt`. If `maxwidth > 0`, keep widths
with `width * dt <= maxwidth`; otherwise keep widths up to $(MAX_DOWNFACT) samples.
Falls back to `[2]` if nothing is left.
"""
function select_downfacts(dt::Real, maxwidth::Real)
    ds = if maxwidth > 0
        [d for d in DEFAULT_DOWNFACTS if d * dt <= maxwidth]
    else
        [d for d in DEFAULT_DOWNFACTS if d <= MAX_DOWNFACT]
    end
    return isempty(ds) ? [2] : ds
end
