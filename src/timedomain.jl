# Methods on TimeDomainRadioData's `TimeSeries` and `DMTransform`, which carry their
# own sampling time and DMs. Candidate times are, as for plain arrays, seconds
# from the start of the data, `starttime(x)`, and refer to `reffreq(x)`.

"""
    single_pulse_search(ts::TimeSeries, args...; kwargs...)

Search `ts` for single pulses, as `single_pulse_search(x, dt, args...; dm, kwargs...)`, with
its sampling time and DM. Candidate times are seconds from `starttime(ts)`.
"""
function single_pulse_search(ts::TimeSeries, args...; kwargs...)
    return single_pulse_search(
        parent(ts), sampletime(ts), args...; dm = dm(ts), kwargs...
    )
end

"""
    single_pulse_search(dmt::DMTransform, args...; kwargs...)

Search every DM of `dmt`, as `single_pulse_search(X, dt, dms, args...; kwargs...)`, with its
sampling time and DMs. Candidate times are seconds from `starttime(dmt)`.
"""
function single_pulse_search(dmt::DMTransform, args...; kwargs...)
    return single_pulse_search(
        parent(dmt), sampletime(dmt), dms(dmt), args...; kwargs...
    )
end
