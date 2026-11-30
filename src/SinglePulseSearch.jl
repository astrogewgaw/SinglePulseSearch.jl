"""
    SinglePulseSearch

Matched-filter search for single pulses in dedispersed time series (Cordes & McLaughlin
2003, ApJ 596, 1142), following PRESTO's `single_pulse_search.py`.
"""
module SinglePulseSearch

using FFTW: plan_rfft, plan_irfft
using LinearAlgebra: mul!
using Statistics: median, std

export single_pulse_search, SinglePulseCandidate, SearchConfig, DEFAULT_DOWNFACTS

include("types.jl")
include("detrend.jl")
include("kernels.jl")
include("prune.jl")
include("search.jl")

end
