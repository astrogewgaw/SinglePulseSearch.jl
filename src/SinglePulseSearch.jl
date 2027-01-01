"""
    SinglePulseSearch

Matched-filter search for single pulses in dedispersed time series (Cordes & McLaughlin
2003, ApJ 596, 1142), following PRESTO's `single_pulse_search.py`.
"""
module SinglePulseSearch

using FFTW: plan_irfft, plan_rfft
using LinearAlgebra: mul!
using Statistics: mean, median, std
using TimeDomainRadioData: DMTransform, TimeSeries, dm, dms, sampletime

export SearchConfig, SinglePulseCandidate, single_pulse_search

include("types.jl")
include("detrend.jl")
include("kernels.jl")
include("prune.jl")
include("search.jl")
include("timedomain.jl")

end
