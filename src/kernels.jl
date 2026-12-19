"""
    boxcar_kernel(d, fftlen)

Boxcar of `d` taps of height `1/√d` in a length-`fftlen` buffer, centred circularly on the
first element (PRESTO's layout). The `1/√d` scaling keeps unit-variance white noise at unit
variance after convolution.
"""
function boxcar_kernel(d::Integer, fftlen::Integer)
    1 <= d <= fftlen || throw(ArgumentError("boxcar width $d must be in 1:$fftlen"))
    kern = zeros(Float32, fftlen)
    kern[1:(d ÷ 2 + 1)] .= 1
    nwrap = isodd(d) ? d ÷ 2 : d ÷ 2 - 1
    nwrap > 0 && (kern[(end - nwrap + 1):end] .= 1)
    kern ./= sqrt(Float32(d))
    return kern
end

"""
    Workspace(fftlen, downfacts)

FFT plans, boxcar kernel spectra and buffers for searching chunks of `fftlen` samples.
A workspace is not thread-safe; use one per task.
"""
struct Workspace{F, I}
    fftlen::Int
    downfacts::Vector{Int}
    kernels::Vector{Vector{ComplexF32}}
    chunk::Vector{Float32}
    spec::Vector{ComplexF32}
    prod::Vector{ComplexF32}
    out::Vector{Float32}
    fwd::F
    inv::I
end

function Workspace(fftlen::Integer, downfacts::AbstractVector{<:Integer})
    chunk = zeros(Float32, fftlen)
    spec = zeros(ComplexF32, fftlen ÷ 2 + 1)
    prod = similar(spec)
    out = similar(chunk)
    fwd = plan_rfft(chunk)
    inv = plan_irfft(prod, fftlen)
    kernels = [fwd * boxcar_kernel(d, fftlen) for d in downfacts]
    return Workspace(
        Int(fftlen),
        collect(Int, downfacts),
        kernels,
        chunk,
        spec,
        prod,
        out,
        fwd,
        inv,
    )
end

"""
    convolve!(ws, k)

Circularly convolve `ws.chunk` with the `k`-th boxcar, given that `ws.spec` already holds
the
spectrum of `ws.chunk`. The result is written to (and returned as) `ws.out`.
"""
function convolve!(ws::Workspace, k::Integer)
    ws.prod .= ws.spec .* ws.kernels[k]
    mul!(ws.out, ws.inv, ws.prod)   # c2r transforms overwrite their input; prod is scratch
    return ws.out
end
