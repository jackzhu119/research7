from statistics import mean, median

GRID = 40


def ceildiv(a, b):
    return -((-a) // b)


def grid_anchor(marker, delta, phase):
    return ceildiv(marker + delta - phase, GRID)


def feasibility(rows, phase, detector_span=False):
    intervals = []
    for row in rows:
        m = row["sample"]
        d = row["global_delay_samples"]
        other = row["local_delay_samples"] if detector_span else d
        lower_choice = grid_anchor(m, min(d, other), phase)
        upper_choice = grid_anchor(m, max(d, other), phase)
        intervals.append((phase + GRID * (lower_choice-1) - m, phase + GRID*upper_choice - m))
    if not intervals:
        return None
    lo = max(a for a, _ in intervals)
    hi = min(b for _, b in intervals)
    return {"strict_lower":lo,"inclusive_upper":hi,"compatible":lo < hi}


def summarize(rows, calibration):
    resolved = [row for row in rows if row["global_delay_samples"] is not None]
    c = calibration["constant_native_samples"]
    result = {"planned":len(rows),"measured":len(resolved),
              "unresolved":len(rows)-len(resolved),"positive":sum(row["polarity"]>0 for row in resolved)}
    if not resolved:
        result["timing_indeterminate"] = True
        return result
    delays = [row["global_delay_samples"] for row in resolved]
    result.update(
        min_delay_samples=min(delays), median_delay_samples=median(delays), max_delay_samples=max(delays),
        mean_abs_uncorrected_samples=mean(abs(d) for d in delays),
        mean_abs_frozen_corrected_samples=mean(abs(d-c) for d in delays),
        maximum_abs_frozen_residual_samples=max(abs(d-c) for d in delays),
        minimax_fixed_offset_radius_samples=(max(delays)-min(delays))/2,
        phase_zero_frozen_correction_agrees=sum(
            grid_anchor(row["sample"], row["global_delay_samples"],0)
            == grid_anchor(row["sample"],c,0) for row in resolved),
        phases=[{"phase":r,"primary":feasibility(resolved,r),
                 "between_estimators":feasibility(resolved,r,True)}
                for r in range(GRID)],
    )
    return result
