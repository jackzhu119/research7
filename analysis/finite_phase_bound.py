"""Finite waveform-length bounds from exact phase quadratures and second moments."""

from math import cos, pi, sin, sqrt


def finite_envelope(max_weight, tail_norm, moment_gain, radial_gain,
                    quadratic_norm, phase_budget, moment_error):
    """Upper-envelope estimate for one choice of correction operator.

    The formula is an upper bound when its input norms are exact or upper
    bounds. The phase budget is the Euclidean norm of a principal angle vector
    with radius at most pi.
    """
    radius = phase_budget
    if not 0 <= radius <= pi:
        raise ValueError("Phase radius must lie between zero and pi.")
    cap = max_weight * radius
    intercept = tail_norm * radius + moment_gain * moment_error
    linear = cos(radius / 2) - radial_gain * sin(radius / 2)
    quadratic = moment_gain * quadratic_norm
    denominator = linear - quadratic * cap
    upper = min(cap, intercept / denominator) if denominator > 0 else cap
    if quadratic > 0 and linear > 0:
        discriminant = linear * linear - 4 * quadratic * intercept
        if discriminant > 0:
            spread = sqrt(discriminant)
            further_root = (linear + spread) / (2 * quadratic)
            if cap < further_root:
                upper = min(upper, 2 * intercept / (linear + spread))
    return float(upper)
