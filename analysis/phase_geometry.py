"""First-order waveform variation under fixed global spectra and local moments."""

import numpy as np

if __package__:
    from .aperiodic_moments import block_cross_moment_jacobian, block_cross_moments
else:
    from aperiodic_moments import block_cross_moment_jacobian, block_cross_moments


def phase_derivatives(spectrum, length):
    """Differentiate the waveform for common phase at each rotatable Fourier bin."""
    bins = np.arange(1, (length + 1) // 2)
    harmonics = np.exp(2j * np.pi * np.outer(np.arange(length), bins) / length)
    derivative = (-2 / length) * np.imag(spectrum[:, bins][:, None, :] * harmonics)
    weight = np.sqrt(2 / length) * np.linalg.norm(spectrum[:, bins], axis=0)
    return bins, derivative, weight


def moment_jacobian(waveform, derivative, blocks, lags):
    """Retain unique zero-lag pairs and omit the globally dependent final block."""
    channels = waveform.shape[0]
    upper_i, upper_j = np.triu_indices(channels)
    parts = []
    for lag in lags:
        part = block_cross_moment_jacobian(waveform, derivative, blocks, lag)
        if lag == 0:
            part = part[:-1, upper_i, upper_j, :]
        parts.append(part.reshape(-1, derivative.shape[-1]))
    return np.concatenate(parts, axis=0)


def tangent_witness(jacobian, weight):
    """Return an SVD witness of dimension columns minus rows and its fastest direction.

    The row-count witness avoids selecting a numerical rank. It need not span
    the entire kernel when the matrix is rank deficient.
    """
    rows, columns = jacobian.shape
    if rows >= columns:
        raise ValueError("The row-count witness needs more columns than rows.")
    _, singular, right = np.linalg.svd(jacobian, full_matrices=True)
    basis = right[rows:].T
    _, speeds, coordinates = np.linalg.svd(weight[:, None] * basis, full_matrices=False)
    return singular, basis, speeds, basis @ coordinates[0]


def moved_waveform(spectrum, bins, direction, step, length):
    """Rotate both members of each real conjugate pair by opposite phases."""
    moved = spectrum.copy()
    moved[:, bins] *= np.exp(1j * step * direction)
    return np.fft.irfft(moved, n=length)


def all_moments(waveform, blocks, lags):
    return np.concatenate([
        block_cross_moments(waveform, blocks, lag).ravel() for lag in lags
    ])
