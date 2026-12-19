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

# Python-style indexing helpers, used to reproduce PRESTO's slicing exactly.
_pyindex(i::Integer, n::Integer) = (i < 0 ? n + i : i) + 1
_pystop(i::Integer, n::Integer) = i < 0 ? n + i : min(i, n)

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
    hicut = (argmax(view(s, (h + 2):n) .- view(s, (h + 1):(n - 1))) - 1) + h - 2
    kept = view(s, (locut + 1):_pystop(hicut, n))
    std_stds = isempty(kept) ? NaN : std(kept; corrected = false)
    median_stds = s[_pyindex(fld(locut + hicut, 2), n)]
    return median_stds, std_stds
end

"""
    normalise_blocks!(ts, detrendlen; fast = false, badblocks = true) -> isbad::BitVector

Split `ts` into blocks of `detrendlen` samples (the last block takes the remainder),
detrend each block, divide it by its robust standard deviation and zero out bad blocks,
all in place. Returns a mask over blocks that is `true` for bad or dead blocks.

Dead blocks (σ ≤ 10⁻³ × median σ) are always flagged. If `badblocks` is set, blocks whose
σ is more than 4 spreads from the pseudo-median are flagged as well.
"""
function normalise_blocks!(
        ts::AbstractVector{T},
        detrendlen::Integer;
        fast::Bool = false,
        badblocks::Bool = true,
    ) where {T <: AbstractFloat}
    N = length(ts)
    numblocks = N ÷ detrendlen
    numblocks >= 3 || throw(
        ArgumentError(
            "need at least 3 blocks of $detrendlen samples, got $N samples"
        ),
    )
    ranges = block_ranges(N, detrendlen)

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

    median_stds, std_stds = pseudo_median(stds)
    isbad = falses(numblocks)
    dead = stds .<= 1.0e-3 * median(stds)
    if badblocks
        lo, hi = median_stds - 4std_stds, median_stds + 4std_stds
        isbad .= (stds .< lo) .| (stds .> hi)
    end
    isbad .|= dead
    stds[isbad] .= median_stds

    for (ii, r) in enumerate(ranges)
        view(ts, r) ./= stds[ii]
    end
    for (ii, r) in enumerate(ranges)
        isbad[ii] && fill!(view(ts, r), zero(T))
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
