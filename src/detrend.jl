"""
    linear_detrend!(x)

Subtract the least-squares straight line from `x` in place (like `scipy.signal.detrend`
with `type="linear"`).
"""
function linear_detrend!(x::AbstractVector{T}) where {T <: AbstractFloat}
    n = length(x)
    n == 0 && return x
    tm = (n - 1) / 2
    xm = sum(Float64, x) / n
    num = 0.0
    @inbounds for i in 1:n
        num += (i - 1 - tm) * (x[i] - xm)
    end
    den = n * (n^2 - 1) / 12   # Σ (t - t̄)²
    slope = den > 0 ? num / den : 0.0
    @inbounds for i in 1:n
        x[i] = T(x[i] - (xm + slope * (i - 1 - tm)))
    end
    return x
end

"""
    robust_std(sorted)

PRESTO's trimmed standard deviation about zero of an already sorted, zero-mean block:
drop `n ÷ 40` values at each end, and scale by `1.148` to correct for the 5% trim of a
Gaussian.
"""
function robust_std(sorted::AbstractVector)
    n = length(sorted)
    trim = n ÷ 40
    s = 0.0
    @inbounds for i in (trim + 1):(n - trim)
        s += Float64(sorted[i])^2
    end
    return sqrt(s / (0.95 * n)) * 1.148
end

"""
    pseudo_median(stds) -> (median_stds, std_stds)

PRESTO's estimate of the typical block standard deviation and its spread. Outliers are
cut off at the largest gaps in the sorted values below and above the middle, and the
median and (population) standard deviation of what remains are returned.
"""
function pseudo_median(stds::AbstractVector{<:Real})
    s = sort(Float64.(stds))
    n = length(s)
    n >= 3 || throw(ArgumentError("need at least 3 blocks, got $n"))
    h = n ÷ 2
    locut = argmax(view(s, 2:(h + 1)) .- view(s, 1:h))            # = numpy argmax + 1
    hicut = argmax(view(s, (h + 2):n) .- view(s, (h + 1):(n - 1))) + h
    kept = view(s, (locut + 1):hicut)
    std_stds = std(kept; corrected = false)
    median_stds = s[(locut + hicut) ÷ 2 + 1]
    return median_stds, std_stds
end

"""
    refit_without_pulse(block, width) -> (newblock, σ)

Leave out the `width` samples of a detrended `block` with the largest sum, and return the
block detrended by a line fit to the other samples, and their robust standard deviation.
"""
function refit_without_pulse(block::AbstractVector, width::Integer)
    n = length(block)
    lo = argmax(i -> sum(view(block, i:(i + width - 1))), 1:(n - width + 1))
    rest = [1:(lo - 1); (lo + width):n]
    t̄, x̄ = mean(rest), mean(Float64, view(block, rest))
    slope = sum(i -> (i - t̄) * (block[i] - x̄), rest) / sum(i -> abs2(i - t̄), rest)
    newblock = [block[i] - (x̄ + slope * (i - t̄)) for i in 1:n]
    return newblock, robust_std(sort(newblock[rest]))
end

"""
    normalise_blocks!(
        ts, detrendlen; fast = false, badblocks = true, maxdownfact = MAX_DOWNFACT
    ) -> isbad::BitVector

Split `ts` into blocks of `detrendlen` samples (the last block takes the remainder),
detrend each block, divide it by its robust standard deviation and zero out bad blocks,
all in place. Returns a mask over blocks that is `true` for bad or dead blocks.

Dead blocks (constant, or with σ ≤ 10⁻³ × median σ) are always flagged. If `badblocks` is
set, blocks whose σ is more than 4 spreads from the pseudo-median are flagged as well, unless
it is normal without the brightest `maxdownfact` samples of the block. Unlike in PRESTO,
constant blocks (padding) do not count towards the median, the pseudo-median or the spread.
"""
function normalise_blocks!(
        ts::AbstractVector{T},
        detrendlen::Integer;
        fast::Bool = false,
        badblocks::Bool = true,
        maxdownfact::Integer = MAX_DOWNFACT,
    ) where {T <: AbstractFloat}
    N = length(ts)
    numblocks = N ÷ detrendlen
    numblocks >= 3 || throw(
        ArgumentError(
            "need at least 3 blocks of $detrendlen samples, got $N samples"
        ),
    )
    ranges = block_ranges(N, detrendlen)

    flat = [allequal(view(ts, r)) for r in ranges]
    stds = zeros(Float64, numblocks)
    tmp = similar(ts, 0)
    for (ii, r) in enumerate(ranges)
        block = view(ts, r)
        resize!(tmp, length(block))
        if fast
            copyto!(tmp, block)
            sort!(tmp)
            med = tmp[length(tmp) ÷ 2 + 1]
            block .-= med
            tmp .-= med
        else
            linear_detrend!(block)
            copyto!(tmp, block)
            sort!(tmp)
        end
        stds[ii] = robust_std(tmp)
    end

    isbad = BitVector(flat)
    live = stds[.!flat]
    isempty(live) || (isbad .|= stds .<= 1.0e-3 * median(live))
    if badblocks && length(live) >= 3
        median_stds, std_stds = pseudo_median(live)
        # The σ of blocks of pure noise already scatter by this much.
        std_stds = max(std_stds, median_stds / sqrt(2detrendlen))
        lo, hi = median_stds - 4std_stds, median_stds + 4std_stds
        # A bright pulse also raises the σ of its block: keep the block if σ is normal
        # without the pulse.
        for ii in findall(>(hi), stds)
            newblock, σ = refit_without_pulse(view(ts, ranges[ii]), maxdownfact)
            if lo <= σ <= hi
                view(ts, ranges[ii]) .= newblock
                stds[ii] = σ
            end
        end
        isbad .|= (stds .< lo) .| (stds .> hi)
    end

    for (ii, r) in enumerate(ranges)
        block = view(ts, r)
        isbad[ii] ? fill!(block, zero(T)) : (block ./= stds[ii])
    end
    return isbad
end

"""
    block_ranges(N, detrendlen)

Index ranges of the detrending blocks; the last block absorbs the remainder.
"""
function block_ranges(N::Integer, detrendlen::Integer)
    numblocks = N ÷ detrendlen
    return [
        ((ii - 1) * detrendlen + 1):(ii == numblocks ? N : ii * detrendlen) for
            ii in 1:numblocks
    ]
end
