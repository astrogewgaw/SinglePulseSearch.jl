# Shared loop of PRESTO's prune_related1 / prune_related2. Candidates must be sorted by
# bin. Returns a removal mask. The loop structure, including that a candidate already
# marked for removal keeps eliminating later ones in the inner loop, follows PRESTO.
function _prune_mask(bins, sigmas, window::Integer, prox)
    n = length(bins)
    remove = falses(n)
    for ii in 1:(n - 1)
        remove[ii] && continue
        xbin, xsigma = bins[ii], sigmas[ii]
        for jj in (ii + 1):n
            dist = abs(bins[jj] - xbin)
            dist > window && break
            remove[jj] && continue
            if dist <= prox(ii, jj)
                if xsigma > sigmas[jj]
                    remove[jj] = true
                else
                    remove[ii] = true
                end
            end
        end
    end
    return remove
end

"""
    prune_related1(bins, sigmas, downfact) -> keep::BitVector

Among detections at one boxcar width, keep only the strongest of those within
`downfact ÷ 2` samples of each other. `bins` must be sorted.
"""
function prune_related1(
        bins::AbstractVector{<:Integer}, sigmas::AbstractVector{<:Real}, downfact::Integer
    )
    window = downfact ÷ 2
    return .!_prune_mask(bins, sigmas, window, (_, _) -> window)
end

"""
    prune_related2(cands, downfacts) -> Vector{SinglePulseCandidate}

Across boxcar widths, remove a candidate when a stronger one lies within
`max(d₁ ÷ 2, d₂ ÷ 2, 1)` samples. `cands` must be sorted by sample.
"""
function prune_related2(cands::AbstractVector{SinglePulseCandidate}, downfacts)
    isempty(cands) && return SinglePulseCandidate[]
    bins = [c.sample for c in cands]
    sigmas = [c.sigma for c in cands]
    prox(ii, jj) = max(cands[ii].downfact ÷ 2, cands[jj].downfact ÷ 2, 1)
    remove = _prune_mask(bins, sigmas, maximum(downfacts) ÷ 2, prox)
    return cands[.!remove]
end

"""
    prune_border_cases(cands, offregions) -> Vector{SinglePulseCandidate}

Remove candidates whose boxcar overlaps a padded region. `offregions` holds sorted
`(off, on)` pairs of zero-based sample indices: `off` is the last good sample before a gap
and `on` the first good sample after it. A candidate is removed if
`sample + downfact ÷ 2 > off` and `sample - downfact ÷ 2 < on`.
`cands` must be sorted by sample.

PRESTO under Python 3 computes the boxcar edges with float division (`downfact/2`); this
uses the integer division of the original Python 2 code.
"""
function prune_border_cases(cands::AbstractVector{SinglePulseCandidate}, offregions)
    isempty(offregions) && return collect(cands)
    remove = falses(length(cands))
    first_off = first(first(offregions))
    for ii in length(cands):-1:1
        c = cands[ii]
        loside = c.sample - c.downfact ÷ 2
        hiside = c.sample + c.downfact ÷ 2
        hiside < first_off && break
        for (off, on) in offregions
            if hiside > off && loside < on
                remove[ii] = true
            end
        end
    end
    return cands[.!remove]
end
