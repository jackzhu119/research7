"""Describe timing-only archive consistency under two software time origins."""

from math import isfinite
import numpy as np


def nullable(number):
    if number is None or not isfinite(number):
        return None
    return float(number)


def geometry(times,prompt,amp_start,amp_end,running,fs,n,settings):
    cue,go,off=times.T
    finite=np.isfinite(times).all(axis=1)
    span=n/fs
    last=(n-1)/fs
    pre,post=settings["pre_interval"],settings["post_interval"]
    first=go+pre[0]
    finish=go+post[1]
    lawful=finite&(go>=cue)&(off>=go)
    rule=lawful&(first>=cue)&(finish<=off)
    def under(origin):
        if not isfinite(origin):
            return {"events_strictly_inside":None,"window_pairs_inside_acquisition":None,
                    "stage_and_acquisition_compatible":None}
        lo,hi=first-origin,finish-origin
        inside_pair=lawful&(lo>=0)&(hi<=span)
        event=lawful&(cue-origin>=0)&(off-origin<=last)
        return {"events_strictly_inside":int(sum(event)),
                "window_pairs_inside_acquisition":int(sum(inside_pair)),
                "stage_and_acquisition_compatible":int(sum(inside_pair&rule))}
    allowed=[None,None]
    if finite.any() and isfinite(prompt):
        allowed=[float(-np.min(first[finite]-prompt)),
                 float(span-np.max(finish[finite]-prompt))]
    return {
        "table_rows":len(times),"rows_finite_all_three":int(sum(finite)),"rows_monotone":int(sum(lawful)),
        "rows_stage_interval_pair_geometry":int(sum(rule)),
        "separate_software_origins":{"prompt_subtraction":under(prompt),"amplifier_subtraction":under(amp_start)},
        "prompt_minus_amp_start_seconds":nullable(prompt-amp_start),
        "native_duration_inclusive_span_seconds":last,
        "native_duration_end_exclusive_seconds":span,
        "amp_span_minus_native_window_duration_seconds":nullable(amp_end-amp_start-span),
        "amp_span_minus_native_last_sample_seconds":nullable(amp_end-amp_start-last),
        "running_time_minus_native_duration_seconds":nullable(running-span),
        "compatible_additive_offset_interval_from_prompt_clock_seconds":allowed,
        "stage_margin_pre_seconds":nullable(np.min((first-cue)[finite])) if finite.any() else None,
        "stage_margin_post_seconds":nullable(np.min((off-finish)[finite])) if finite.any() else None,
    }
