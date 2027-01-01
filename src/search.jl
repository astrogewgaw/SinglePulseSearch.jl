# Search one (already copied) Float32 time series. `ts` is modified in place.
function _search!(
        ws::Workspace,
        ts::Vector{Float32},
        dt::Real,
        dm::Real,
        cfg::SearchConfig,
        geom::SearchGeometry,
        offregions,
    )
    (; detrendlen, chunklen, overlap) = geom
    (; threshold) = cfg
    downfacts = ws.downfacts
    cands = SinglePulseCandidate[]

    # Padding at the very end of the data is dropped, as in PRESTO.
    if offregions !== nothing && !isempty(offregions)
        off, on = last(offregions)
        on == length(ts) - 1 && resize!(ts, off + 1)
    end

    N = length(ts)
    numblocks = N ÷ detrendlen
    if numblocks < 3
        @warn "Skipping DM = $dm: $N samples is fewer than 3 blocks of $detrendlen samples."
        return cands
    end
    # The FFTs would spread a single NaN or Inf over its whole chunk.
    all(isfinite, ts) ||
        throw(ArgumentError("the time series at DM = $dm has NaN or Inf samples"))
    isbad = normalise_blocks!(
        ts,
        detrendlen;
        fast = cfg.fast,
        badblocks = cfg.badblocks,
        maxdownfact = maximum(downfacts),
    )
    blockbad(bin) = isbad[min(bin ÷ detrendlen, numblocks - 1) + 1]

    chunk = ws.chunk
    hibins = Int[]
    hivals = Float32[]
    numchunks = cld(N, chunklen)
    for c in 0:(numchunks - 1)
        start = c * chunklen                 # zero-based index of the first valid sample
        loind = start - overlap
        hiind = loind + ws.fftlen
        fill!(chunk, 0)
        srclo, srchi = max(loind, 0), min(hiind, N)
        copyto!(chunk, srclo - loind + 1, ts, srclo + 1, srchi - srclo)

        numvalid = min(start + chunklen, N) - start
        lowblock = min(start ÷ detrendlen, numblocks - 1)
        highblock = min((start + numvalid - 1) ÷ detrendlen, numblocks - 1)
        all(b -> isbad[b + 1], lowblock:highblock) && continue

        # Unsmoothed (width 1) pass: no pruning, as in PRESTO.
        for k in 1:numvalid
            v = chunk[overlap + k]
            if v > threshold
                bin = start + k - 1
                blockbad(bin) ||
                    push!(cands, SinglePulseCandidate(dm, v, bin * dt, bin, 1))
            end
        end

        mul!(ws.spec, ws.fwd, chunk)
        for (kk, d) in enumerate(downfacts)
            out = convolve!(ws, kk)
            empty!(hibins)
            empty!(hivals)
            for k in 1:numvalid
                v = out[overlap + k]
                if v > threshold
                    push!(hibins, start + k - 1)
                    push!(hivals, v)
                end
            end
            keep = prune_related1(hibins, hivals, d)
            for i in eachindex(hibins)
                keep[i] || continue
                bin = hibins[i]
                blockbad(bin) || push!(
                    cands, SinglePulseCandidate(dm, hivals[i], bin * dt, bin, d)
                )
            end
        end
    end

    # A stable sort by sample reproduces PRESTO's bisect.insort ordering.
    sort!(cands; by = c -> c.sample, alg = MergeSort)
    cands = prune_related2(cands, downfacts)
    if offregions !== nothing && !isempty(offregions)
        cands = prune_border_cases(cands, offregions)
    end
    return cands
end

"""
    single_pulse_search(
        x, dt; dm = 0.0, offregions = nothing, threshold = 5.0, maxwidth = 0.0,
        detrendfact = 1, fast = false, badblocks = true
    )
    single_pulse_search(x, dt, cfg::SearchConfig; dm = 0.0, offregions = nothing)

Search the dedispersed time series `x` (sampling time `dt` seconds) for single pulses by
matched filtering with boxcars, following PRESTO's `single_pulse_search.py`. Returns a
`Vector{SinglePulseCandidate}` sorted by sample. `x` is not modified. Throws an
`ArgumentError` if `x` has NaN or infinite samples.

`dm` is only recorded in the candidates. `offregions`, if given, is a sorted collection of
`(off, on)` pairs of zero-based sample indices delimiting padded stretches of data: `off` is
the last good sample before the padding and `on` the first good sample after it (PRESTO's
`.inf` on/off pairs). Candidates overlapping padding are removed. If the last pair has
`on == length(x) - 1`, the data are treated as padded to the end and truncated after `off`.
See [`SearchConfig`](@ref) for the other options.
"""
function single_pulse_search(
        x::AbstractVector{<:Real},
        dt::Real,
        cfg::SearchConfig;
        dm::Real = 0.0,
        offregions = nothing,
    )
    dt > 0 || throw(ArgumentError("dt must be positive, got $dt"))
    geom = SearchGeometry(cfg)
    ws = Workspace(geom.fftlen, select_downfacts(dt, cfg.maxwidth))
    return _search!(ws, Vector{Float32}(x), dt, dm, cfg, geom, offregions)
end

function single_pulse_search(
        x::AbstractVector{<:Real}, dt::Real; dm::Real = 0.0, offregions = nothing, kwargs...
    )
    return single_pulse_search(x, dt, SearchConfig(; kwargs...); dm, offregions)
end

"""
    single_pulse_search(
        series, dt, dms; ntasks = Threads.nthreads(), offregions = nothing,
        kwargs...
    )
    single_pulse_search(series, dt, dms, cfg::SearchConfig; ntasks, offregions)

Search several dedispersed time series, one per trial DM in `dms`, all with sampling time
`dt`. `series` is either a vector of vectors or a matrix with one column per DM. The trials
are split among `ntasks` tasks. Returns the candidates of all DMs, in the order of `dms`.
"""
function single_pulse_search(
        series::AbstractVector{<:AbstractVector{<:Real}},
        dt::Real,
        dms::AbstractVector{<:Real},
        cfg::SearchConfig;
        ntasks::Integer = Threads.nthreads(),
        offregions = nothing,
    )
    n = length(series)
    length(dms) == n ||
        throw(DimensionMismatch("got $n time series but $(length(dms)) DMs"))
    dt > 0 || throw(ArgumentError("dt must be positive, got $dt"))
    ntasks >= 1 || throw(ArgumentError("ntasks must be positive, got $ntasks"))
    n == 0 && return SinglePulseCandidate[]

    geom = SearchGeometry(cfg)
    downfacts = select_downfacts(dt, cfg.maxwidth)
    parts = collect(Iterators.partition(1:n, cld(n, min(ntasks, n))))
    # FFTW planning is not thread-safe, so build all workspaces before spawning.
    workspaces = [Workspace(geom.fftlen, downfacts) for _ in parts]
    results = Vector{Vector{SinglePulseCandidate}}(undef, n)
    @sync for (ws, part) in zip(workspaces, parts)
        Threads.@spawn for i in part
            results[i] = _search!(
                ws, Vector{Float32}(series[i]), dt, dms[i], cfg, geom, offregions
            )
        end
    end
    return reduce(vcat, results)
end

function single_pulse_search(
        series::AbstractVector{<:AbstractVector{<:Real}},
        dt::Real,
        dms::AbstractVector{<:Real};
        ntasks::Integer = Threads.nthreads(),
        offregions = nothing,
        kwargs...,
    )
    return single_pulse_search(
        series, dt, dms, SearchConfig(; kwargs...); ntasks, offregions
    )
end

function single_pulse_search(
        X::AbstractMatrix{<:Real},
        dt::Real,
        dms::AbstractVector{<:Real},
        args...;
        kwargs...,
    )
    return single_pulse_search(collect(eachcol(X)), dt, dms, args...; kwargs...)
end
