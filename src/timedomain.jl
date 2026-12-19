# Methods on TimeDomainRadioData's `TimeSeries` and `DMTransform`, which carry their
# own sampling time and DMs. Candidate times are, as for plain arrays, seconds
# from the start of the data, `starttime(x)`, and refer to `reffreq(x)`.

"""
    single_pulse_search(ts::TimeSeries; offregions=nothing, kwargs...)
    single_pulse_search(ts::TimeSeries, cfg::SearchConfig; offregions=nothing)

Search `ts` for single pulses, as `single_pulse_search(x, dt; dm)`, with its
sampling time and DM. Candidate times are seconds from `starttime(ts)`.
"""
single_pulse_search(ts::TimeSeries, cfg::SearchConfig; offregions=nothing) =
    single_pulse_search(parent(ts), sampletime(ts), cfg; dm=dm(ts), offregions)

single_pulse_search(ts::TimeSeries; offregions=nothing, kwargs...) =
    single_pulse_search(ts, SearchConfig(; kwargs...); offregions)

"""
    single_pulse_search(dmt::DMTransform; ntasks=Threads.nthreads(), offregions=nothing, kwargs...)
    single_pulse_search(dmt::DMTransform, cfg::SearchConfig; ntasks, offregions)

Search every DM of `dmt`, as `single_pulse_search(X, dt, dms)`, with its
sampling time and DMs. Candidate times are seconds from `starttime(dmt)`.
"""
single_pulse_search(dmt::DMTransform, cfg::SearchConfig; ntasks::Integer=Threads.nthreads(),
                    offregions=nothing) =
    single_pulse_search(collect(eachcol(parent(dmt))), sampletime(dmt), dms(dmt), cfg; ntasks, offregions)

single_pulse_search(dmt::DMTransform; ntasks::Integer=Threads.nthreads(), offregions=nothing, kwargs...) =
    single_pulse_search(dmt, SearchConfig(; kwargs...); ntasks, offregions)
