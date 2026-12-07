"""Uncentered cross-moments within fixed, non-overlapping time blocks."""

import numpy as np


def validate_input(waveform, block_count, lag):
    """Return equal blocks of a real channel-by-sample array."""
    wave = np.asarray(waveform, dtype=float)
    if wave.ndim != 2 or not block_count or wave.shape[1] % block_count:
        raise ValueError("Expected a channel-by-sample array divisible into equal blocks.")
    channels, length = wave.shape
    width = length // block_count
    if not 0 <= lag < width:
        raise ValueError("Lag must be smaller than the block length.")
    return wave.reshape(channels, block_count, width).transpose(1, 0, 2)


def block_cross_moments(waveform, block_count, lag):
    """Average x(t) x(t-lag)^T using only sample pairs contained in the same block."""
    block = validate_input(waveform, block_count, lag)
    width = block.shape[-1]
    current = block[:, :, lag:]
    previous = block[:, :, :width-lag]
    return (current @ previous.swapaxes(1, 2)) / (width-lag)


def block_cross_moment_jacobian(waveform, derivative, block_count, lag):
    """Differentiate each block moment given dx[channel, sample, parameter]."""
    block = validate_input(waveform, block_count, lag)
    channels, length = waveform.shape
    width = block.shape[-1]
    if derivative.shape[:2] != (channels, length) or derivative.ndim != 3:
        raise ValueError("Expected aligned channel, sample and parameter axes.")
    dx = derivative.reshape(channels, block_count, width, derivative.shape[-1]).transpose(1, 0, 2, 3)
    current = block[:, :, lag:]
    previous = block[:, :, :width-lag]
    first = np.einsum("bctk,bdt->bcdk", dx[:, :, lag:], previous)
    second = np.einsum("bct,bdtk->bcdk", current, dx[:, :, :width-lag])
    return (first+second) / (width-lag)
