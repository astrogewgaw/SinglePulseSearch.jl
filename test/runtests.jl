using SinglePulseSearch
using SinglePulseSearch:
    SearchGeometry,
    Workspace,
    block_ranges,
    boxcar_kernel,
    convolve!,
    linear_detrend!,
    normalise_blocks!,
    prune_border_cases,
    prune_related1,
    prune_related2,
    pseudo_median,
    robust_std,
    select_downfacts
using LinearAlgebra: mul!
using Random
using StableRNGs
using Statistics
using Test
using TimeDomainRadioData

function cand(sample, sigma, d)
    return SinglePulseCandidate(0.0, sigma, sample * 1.0e-3, sample, d)
end

# Noise with a slow drift, pulses (one across a chunk edge, one in the last, partial
# chunk), a noisy block and padding: the input of `data/presto.singlepulse`.
function presto_input()
    N = 203_700
    x = randn(StableRNG(8), Float32, N) .+ Float32.(abs2.((1:N) ./ 60_000))
    x[60_001:61_000] .*= 8
    x[90_001:93_000] .= 0
    for (p, w, snr) in (
            (40_400, 1, 15), (79_990, 20, 14), (123_300, 4, 12), (150_400, 100, 15),
            (203_300, 9, 12),
        )
        x[(p + 1):(p + w)] .+= Float32(snr / sqrt(w))
    end
    return x
end

@testset "SinglePulseSearch.jl" begin
    @testset "Configuration" begin
        cfg = SearchConfig()
        @test (
            cfg.threshold, cfg.maxwidth, cfg.detrendfact, cfg.fast, cfg.badblocks,
        ) == (5.0, 0.0, 1, false, true)
        @test_throws ArgumentError SearchConfig(detrendfact = 3)
        @test_throws ArgumentError SearchConfig(maxwidth = -1)
        @test_throws ArgumentError SearchConfig(threshold = NaN)

        g = SearchGeometry(SearchConfig())
        @test (g.detrendlen, g.chunklen, g.fftlen, g.overlap) ==
            (1000, 8000, 8400, 200)
        g = SearchGeometry(SearchConfig(detrendfact = 16))
        @test (g.detrendlen, g.chunklen, g.fftlen, g.overlap) ==
            (16000, 16000, 16384, 192)

        @test select_downfacts(1.0e-3, 0.0) == [2, 3, 4, 6, 9, 14, 20, 30]
        @test select_downfacts(1.0e-3, 0.1) ==
            [2, 3, 4, 6, 9, 14, 20, 30, 45, 70, 100]
        @test select_downfacts(1.0, 0.5) == [2]
    end

    @testset "Boxcar kernels" begin
        n = 64
        for d in (1, 2, 3, 4, 6, 9, 14, 20, 30)
            k = boxcar_kernel(d, n)
            @test count(!iszero, k) == d
            @test sum(k) ≈ sqrt(d)
            @test k[1] != 0   # centred on the first sample
        end
        # Exact layout for one odd and one even width.
        @test findall(!iszero, boxcar_kernel(5, 16)) == [1, 2, 3, 15, 16]
        @test findall(!iszero, boxcar_kernel(4, 16)) == [1, 2, 3, 16]

        ds = [1, 4, 9]
        ws = Workspace(256, ds)
        fill!(ws.chunk, 0)
        ws.chunk[101] = 1
        mul!(ws.spec, ws.fwd, ws.chunk)
        out = convolve!(ws, 2)                  # width 4: covers x[n-2 .. n+1]
        @test findall(>(1.0e-4), out) == [100, 101, 102, 103]
        @test all(≈(0.5; atol = 1.0e-5), out[100:103])

        # Smoothed unit white noise keeps unit variance.
        rng = StableRNG(1)
        ws = Workspace(8192, [9])
        ws.chunk .= randn(rng, Float32, 8192)
        mul!(ws.spec, ws.fwd, ws.chunk)
        @test std(convolve!(ws, 1)) ≈ 1 atol = 0.05
    end

    @testset "Detrending and block statistics" begin
        x = Float32.(3 .+ 0.25 .* (0:999))
        linear_detrend!(x)
        @test maximum(abs, x) < 1.0e-3

        rng = StableRNG(2)
        g = sort(randn(rng, 100_000))
        @test robust_std(g) ≈ 1 rtol = 0.02

        @test block_ranges(3500, 1000) == [1:1000, 1001:2000, 2001:3500]

        # One noisy block and one dead block among 60.
        x = randn(rng, Float32, 60_000)
        x[10_001:11_000] .*= 10
        x[20_001:21_000] .= 0
        isbad = normalise_blocks!(x, 1000)
        @test findall(isbad) == [11, 21]
        @test all(iszero, x[10_001:11_000]) && all(iszero, x[20_001:21_000])
        @test std(x[1:10_000]) ≈ 1 atol = 0.05

        # Dead blocks are flagged even when bad-block detection is off.
        y = randn(rng, Float32, 40_000)
        y[10_001:11_000] .*= 10
        y[20_001:21_000] .= 0
        @test findall(normalise_blocks!(y, 1000; badblocks = false)) == [21]

        # Fast mode removes the block medians.
        z = randn(rng, Float32, 10_000) .+ 7
        normalise_blocks!(z, 1000; fast = true)
        @test abs(median(z)) < 0.1 && isapprox(std(z), 1; atol = 0.05)

        med, spread = pseudo_median([1.0, 1.01, 0.99, 1.02, 0.98, 1.0, 5.0, 0.0])
        @test 0.97 < med < 1.03 && spread < 0.05
    end

    @testset "Pruning" begin
        @test prune_related1([10, 11, 12], [5.0, 7.0, 6.0], 4) ==
            [false, true, false]
        @test prune_related1([10, 20], [5.0, 7.0], 4) == [true, true]
        @test prune_related1(Int[], Float32[], 4) == Bool[]

        cs = [cand(100, 6.0, 1), cand(103, 8.0, 10), cand(120, 7.0, 2)]
        @test prune_related2(cs, [2, 3, 30]) == cs[2:3]
        # Too far apart for the proximity rule max(d₁÷2, d₂÷2, 1) = 1.
        cs = [cand(100, 6.0, 1), cand(102, 8.0, 2)]
        @test prune_related2(cs, [2, 30]) == cs

        cs = [cand(450, 6.0, 2), cand(495, 9.0, 20), cand(700, 7.0, 1)]
        @test prune_border_cases(cs, [(500, 600)]) == cs[[1, 3]]
    end

    @testset "Detection of injected pulses" begin
        rng = StableRNG(3)
        dt = 1.0e-3
        N = 500_000
        x = randn(rng, Float32, N)
        snr = 15.0
        # (zero-based start, width); starts are away from block edges.
        pulses = [(40_400, 1), (123_300, 4), (250_500, 20), (377_600, 30)]
        for (p, w) in pulses
            x[(p + 1):(p + w)] .+= snr / sqrt(w)
        end
        x0 = copy(x)
        cands = single_pulse_search(x, dt; dm = 12.5)
        @test x == x0   # input not modified
        @test issorted(cands; by = c -> c.sample)
        @test all(c -> c.dm == 12.5 && c.time ≈ c.sample * dt, cands)
        @test all(c -> c.sigma > 5, cands)

        for (p, w) in pulses
            near = filter(c -> abs(c.sample - (p + w ÷ 2)) <= max(w ÷ 2, 1), cands)
            @test length(near) == 1
            best = only(near)
            @test best.downfact == w
            @test 12 < best.sigma < 18
        end
        # Few false alarms elsewhere in 5×10⁵ samples at 5σ.
        @test length(cands) - length(pulses) <= 10

        # A width-100 pulse needs maxwidth ≥ 0.1 s.
        y = randn(rng, Float32, N)
        y[300_201:300_300] .+= snr / 10
        best = argmax(c -> c.sigma, single_pulse_search(y, dt; maxwidth = 0.1))
        @test best.downfact == 100 && abs(best.sample - 300_250) <= 5
        best = argmax(c -> c.sigma, single_pulse_search(y, dt))
        @test best.downfact == 30

        # Same results through an explicit SearchConfig; fast mode still finds the pulses.
        @test single_pulse_search(x, dt, SearchConfig(); dm = 12.5) == cands
        fastc = single_pulse_search(x, dt; fast = true)
        @test all(
            ((p, w),) ->
            any(c -> abs(c.sample - (p + w ÷ 2)) <= max(w ÷ 2, 1), fastc),
            pulses,
        )
    end

    @testset "Same candidates as PRESTO" begin
        # Written by PRESTO's own single_pulse_search.py, at commit a4899763
        # (31 December 2026), run with `-p -m 0.15`, with numpy in place of its FFT and of scipy's
        # `detrend`.
        lines = readlines(joinpath(@__DIR__, "data", "presto.singlepulse"))
        rows = [split(l) for l in lines if !startswith(l, "#")]
        cands = single_pulse_search(presto_input(), 1.0e-3; maxwidth = 0.15)
        @test [(c.sample, c.downfact) for c in cands] ==
            [(parse(Int, r[4]), parse(Int, r[5])) for r in rows]
        # PRESTO prints σ with two decimals.
        @test all(
            ((c, r),) -> abs(c.sigma - parse(Float64, r[2])) < 0.01, zip(cands, rows)
        )
    end

    @testset "Wide boxcars do not wrap around a chunk" begin
        x = randn(StableRNG(9), Float32, 200_000)
        x[8_061:8_090] .+= 12                  # bright, just after the first chunk
        cands = single_pulse_search(x, 1.0e-3; maxwidth = 0.3, badblocks = false)
        @test any(c -> abs(c.sample - 8_075) <= 1 && c.downfact == 30, cands)
        @test !any(c -> c.sample < 7_000 && c.sigma > 7, cands)
    end

    @testset "NaN and Inf" begin
        x = randn(StableRNG(10), Float32, 20_000)
        for bad in (NaN32, Inf32)
            x[5_000] = bad
            @test_throws ArgumentError single_pulse_search(x, 1.0e-3)
        end
    end

    @testset "Noise only" begin
        rng = StableRNG(4)
        cands = single_pulse_search(
            randn(rng, Float32, 1_000_000), 1.0e-3; threshold = 6.0
        )
        @test length(cands) <= 5
        @test isempty(
            @test_logs (:warn, r"fewer than 3 blocks") single_pulse_search(
                randn(rng, 2_500), 1.0e-3
            )
        )
    end

    @testset "Bad blocks and padding" begin
        rng = StableRNG(5)
        x = randn(rng, Float32, 200_000)
        x[50_001:51_000] .*= 20               # RFI block
        x[50_500] += 500                       # bright spike inside it
        @test !any(c -> 50_000 <= c.sample < 51_000, single_pulse_search(x, 1.0e-3))
        @test any(
            c -> c.sample == 50_499, single_pulse_search(x, 1.0e-3; badblocks = false)
        )

        # A pulse next to a padded region is removed.
        y = randn(rng, Float32, 200_000)
        y[100_001:110_000] .= 0                # padding, zero-based 100_000:109_999
        y[99_981:100_000] .+= 15 / sqrt(20)    # pulse ending at the padding
        y[150_001:150_020] .+= 15 / sqrt(20)
        off = [(99_999, 110_000)]   # last good sample, first good sample
        c1 = single_pulse_search(y, 1.0e-3; badblocks = false)
        c2 = single_pulse_search(y, 1.0e-3; badblocks = false, offregions = off)
        @test any(c -> abs(c.sample - 99_990) <= 10, c1)
        @test !any(c -> abs(c.sample - 99_990) <= 10, c2)
        @test any(c -> abs(c.sample - 150_010) <= 10, c2)

        # Padding, even over most of the data, does not change which blocks are bad.
        for pad in (0.0f0, 7.3f0), ngood in (400_000, 100_000)
            p = randn(rng, Float32, 1_000_000) .+ pad
            p[50_501:50_510] .+= 12 / sqrt(10)
            p[(ngood + 1):end] .= pad
            good = p[1:ngood]
            @test single_pulse_search(p, 1.0e-3) == single_pulse_search(good, 1.0e-3)
            @test any(c -> abs(c.sample - 50_505) <= 5, single_pulse_search(p, 1.0e-3))
        end
        @test isempty(single_pulse_search(fill(7.3f0, 10_000), 1.0e-3))

        # With few blocks, only the noisy one is flagged.
        for nblocks in (3, 10, 30)
            b = randn(rng, Float32, 1_000nblocks)
            @test !any(normalise_blocks!(copy(b), 1_000))
            b[1_001:2_000] .*= 3
            @test findall(normalise_blocks!(b, 1_000)) == [2]
        end

        # A bright, wide pulse raises the σ of its block, but the block is kept.
        b = randn(rng, Float32, 200_000)
        b[50_401:50_500] .+= 4
        @test !any(normalise_blocks!(copy(b), 1_000; maxdownfact = 100))
        @test any(
            c -> c.downfact == 100 && abs(c.sample - 50_450) <= 5,
            single_pulse_search(b, 1.0e-3; maxwidth = 0.1),
        )

        # Padding at the very end of the data is dropped before searching.
        z = randn(rng, Float32, 100_000)
        z[90_001:end] .= 0
        z[95_000] = 1000
        @test isempty(
            filter(
                c -> c.sample >= 90_000,
                single_pulse_search(z, 1.0e-3; offregions = [(89_999, 99_999)]),
            ),
        )
    end

    @testset "Multiple DMs" begin
        rng = StableRNG(6)
        dms = [0.0, 10.0, 20.0, 30.0, 40.0]
        series = [randn(rng, Float32, 100_000) for _ in dms]
        for (i, s) in enumerate(series)
            s[(15_000i + 1):(15_000i + 10)] .+= 15 / sqrt(10)
        end
        expected = reduce(
            vcat,
            [single_pulse_search(s, 1.0e-3; dm) for (s, dm) in zip(series, dms)],
        )
        @test single_pulse_search(series, 1.0e-3, dms) == expected
        @test single_pulse_search(series, 1.0e-3, dms; ntasks = 3) == expected
        @test single_pulse_search(series, 1.0e-3, dms, SearchConfig(); ntasks = 2) ==
            expected
        @test single_pulse_search(reduce(hcat, series), 1.0e-3, dms; ntasks = 4) ==
            expected
        @test all(dm -> any(c -> c.dm == dm, expected), dms)
        @test_throws DimensionMismatch single_pulse_search(series, 1.0e-3, dms[1:2])
        @test isempty(single_pulse_search(Vector{Float32}[], 1.0e-3, Float64[]))
    end

    @testset "TimeDomainRadioData" begin
        rng = StableRNG(7)
        dms = [0.0, 10.0, 20.0]
        X = randn(rng, Float32, 50_000, 3)
        at = (10_500, 20_500, 40_500)          # mid-block, clear of bad-block flagging
        for j in 1:3
            X[(at[j] + 1):(at[j] + 10), j] .+= 15 / sqrt(10)
        end
        ts = TimeSeries(X[:, 2]; tsamp = 1.0e-3, tstart = 60000.0, dm = 10.0, fref = 1500.0)
        @test single_pulse_search(ts) ==
            single_pulse_search(X[:, 2], 1.0e-3; dm = 10.0)
        @test single_pulse_search(ts; threshold = 6.0) ==
            single_pulse_search(X[:, 2], 1.0e-3; dm = 10.0, threshold = 6.0)
        @test single_pulse_search(ts, SearchConfig(; fast = true)) ==
            single_pulse_search(
            X[:, 2], 1.0e-3, SearchConfig(; fast = true); dm = 10.0
        )
        @test any(
            c -> c.dm == 10.0 && abs(c.sample - at[2]) ≤ 10, single_pulse_search(ts)
        )

        dmt = DMTransform(X; dms, tsamp = 1.0e-3, tstart = 60000.0)
        expected = single_pulse_search(X, 1.0e-3, dms)
        @test single_pulse_search(dmt) == expected
        @test single_pulse_search(dmt; ntasks = 2) == expected
        @test single_pulse_search(dmt, SearchConfig(); ntasks = 3) == expected
        @test all(
            j -> any(c -> c.dm == dms[j] && abs(c.sample - at[j]) ≤ 10, expected),
            1:3,
        )
    end
end
