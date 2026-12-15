"""Shared-phase EEG surrogates in the frozen decoder's input coordinates."""
import hashlib
import operator
import numpy as np


def _batch(x):
    x = np.asarray(x)
    if (x.ndim != 3 or x.shape[0] == 0 or x.shape[1] != 3 or x.shape[-1] < 3
            or x.dtype.kind != "f" or not np.isfinite(x).all()):
        raise ValueError("Expected finite real trials by 3 channels by time")
    return x


def paired(x, keys, draw, steps=24):
    """Return projected and plain float32 trials for the same initial phase.

    x is the model input (float32 in the study), not the native electrode file.
    Use the original, unique trial keys. No participant labels enter this function.
    """
    x = _batch(x)
    draw, steps = operator.index(draw), operator.index(steps)
    keys = list(keys)
    if (len(keys) != len(x) or not all(isinstance(k, str) and k for k in keys)
            or len(set(keys)) != len(keys) or draw < 0 or steps < 1):
        raise ValueError("Check trial keys, draw number and projection count")
    n = x.shape[-1]
    f = np.fft.rfft(x.astype(np.float64), axis=-1)
    angles = np.empty((len(keys), f.shape[-1]))
    for j, key in enumerate(keys):
        token = f"r7-phase-pilot-v1/{draw}/{key}".encode()
        seed = int(hashlib.sha256(token).hexdigest()[:16], 16)
        angles[j] = np.random.default_rng(seed).uniform(-np.pi, np.pi, f.shape[-1])
    angles[:, 0] = 0
    if n % 2 == 0:
        angles[:, -1] = 0
    rotated = f * np.exp(1j * angles)[:, None, :]
    plain = np.fft.irfft(rotated, n=n, axis=-1).astype(np.float32)
    current = plain
    values = np.sort(x, axis=-1)
    for _ in range(steps):
        order = np.argsort(current, axis=-1, kind="stable")
        ranks = np.argsort(order, axis=-1, kind="stable")
        matched = np.take_along_axis(values, ranks, axis=-1)
        a = np.sum(np.fft.rfft(matched, axis=-1) * f.conj(), axis=1)
        magnitude = np.abs(a)
        u = np.divide(a, magnitude, out=np.ones_like(a), where=magnitude > 0)
        u[:, 0] = 1
        if n % 2 == 0:
            u[:, -1] = 1
        current = np.fft.irfft(f * u[:, None, :], n=n, axis=-1)
    return current.astype(np.float32), plain


def covariance(x):
    x = _batch(x).astype(np.float64)
    centered = x - x.mean(-1, keepdims=True)
    return (centered @ centered.swapaxes(1, 2)) / (x.shape[-1] - 1)


def log_covariance(x):
    """Six features used by the source-standardized logistic comparator."""
    values, vectors = np.linalg.eigh(covariance(x))
    logs = np.log(np.maximum(values, 1e-10))
    matrix = (vectors * logs[:, None, :]) @ vectors.swapaxes(1, 2)
    i, j = np.triu_indices(3)
    return matrix[:, i, j]


def fidelity(x, v):
    """Per-trial errors and maximum absolute joint circular similarity."""
    x, v = (_batch(w).astype(np.float64) for w in (x, v))
    if x.shape != v.shape:
        raise ValueError("Unpaired shapes")

    def norm(w):
        return np.linalg.norm(w.reshape(len(w), -1), axis=1)

    def gram(f):
        return f[:, :, None] * f[:, None, :].conj()

    f, g = np.fft.rfft(x), np.fft.rfft(v)
    cx, cv = covariance(x), covariance(v)
    if np.any(norm(cx) == 0) or np.any(norm(v) == 0):
        raise ValueError("Relative checks require nonzero energy and input variance")
    cross = np.fft.irfft(np.sum(g * f.conj(), axis=1), n=x.shape[-1])
    return dict(spectral=norm(gram(f) - gram(g)) / norm(gram(f)),
                covariance=norm(cx - cv) / norm(cx),
                marginal=norm(np.sort(x) - np.sort(v)) / norm(x),
                similarity=np.max(abs(cross), axis=1) / (norm(x) * norm(v)),
                log_cov_max=np.max(abs(log_covariance(x) - log_covariance(v)), axis=1))
