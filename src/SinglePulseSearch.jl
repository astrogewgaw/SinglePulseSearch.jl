"""
    SinglePulseSearch

Matched-filter search for single pulses in dedispersed time series (Cordes & McLaughlin
2003, ApJ 596, 1142), following PRESTO's `single_pulse_search.py`.
"""
module SinglePulseSearch

export single_pulse_search, SinglePulseCandidate, SearchConfig, DEFAULT_DOWNFACTS

include("types.jl")
include("detrend.jl")
include("kernels.jl")
include("prune.jl")
include("search.jl")

end
