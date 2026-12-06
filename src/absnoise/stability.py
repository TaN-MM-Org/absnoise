"""More stability measures, and how far each estimate can be trusted
(new in 0.18.0).

`allan_variance` gives the overlapping two-sample variance. This module
adds two relatives in common use for frequency-like data (samples of a
quantity, uniformly spaced; NIST Special Publication 1065, W. J. Riley,
Handbook of Frequency Stability Analysis (2008)), written here through
the "phase" x_k = sum_{i<k} y_i (in units of the sample interval):

* modified Allan variance, which separates white from flicker phase
  noise:  MVAR(m) = sum_j [sum_{i=j}^{j+m-1} (x_{i+2m} - 2 x_{i+m}
  + x_i)]^2 / (2 m^4 N_j);
* overlapping Hadamard variance, a three-sample variance that does not
  see a linear drift of y:  HVAR(m) = sum_j (x_{j+3m} - 3 x_{j+2m}
  + 3 x_{j+m} - x_j)^2 / (6 m^2 N_j);

with N_j the number of terms. For m = 1 the modified variance is the
Allan variance. The tests hold all three against the independent
`allantools` package (when installed) to rounding.

How far can an estimate be trusted? Each of these estimators is a sum
of squares of one fixed linear filter h applied to the data,
v = sum_j (h * y)_j^2 / norm. For a stationary Gaussian process with
autocovariance gamma(l) the filtered series has autocovariance
c(l) = sum_d r_h(d) gamma(l + d), r_h the autocorrelation of h, so the
estimator has, exactly,

    E[v] = N_j c(0) / norm,
    Var[v] = 2 [N_j c(0)^2 + 2 sum_{l=1}^{N_j - 1} (N_j - l) c(l)^2]
             / norm^2

(the mean and variance of a Gaussian quadratic form, trace(Q S) and
2 trace((Q S)^2)). `stability_edf` returns these and the equivalent
degrees of freedom edf = 2 E^2 / Var, the number for which edf v / E
has the mean and variance of a chi-squared variable (Satterthwaite's
approximation); `stability_interval` turns an estimate and its edf into
a confidence interval with the chi-squared quantiles. This needs a
model of the noise (its autocovariance), but no table of noise types:
it is exact for the mean and variance of any stationary Gaussian noise
you can write down, including this package's exponentially correlated
occupation noise. The tests check E and Var against seeded simulation
and the coverage of the intervals.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

__all__ = ["modified_allan_variance", "hadamard_variance",
           "stability_edf", "stability_interval"]

_KINDS = ("allan", "modified", "hadamard")


def _prepare(x, dt, m_list, span):
    y = np.asarray(x, dtype=float).ravel()
    if y.size < 4:
        raise ValueError("need at least 4 samples")
    if not np.all(np.isfinite(y)):
        raise ValueError("series contains non-finite samples")
    dt = float(dt)
    if not (np.isfinite(dt) and dt > 0.0):
        raise ValueError("dt must be finite and positive")
    n = y.size
    top = n // span
    if m_list is None:
        m_list, m = [], 1
        while m <= top:
            m_list.append(m)
            m *= 2
    mf = np.asarray(m_list, dtype=float).ravel()
    if mf.size == 0 or not np.all(np.isfinite(mf)) \
            or np.any(mf != np.round(mf)):
        raise ValueError("each window m must be a whole number of samples")
    ms = mf.astype(int)
    if np.any(ms < 1) or np.any(ms > top):
        raise ValueError(f"each window must satisfy 1 <= m <= len(x)//{span}"
                         f" = {top} for this measure")
    phase = np.concatenate([[0.0], np.cumsum(y)])
    return y, dt, ms, phase


def modified_allan_variance(x, dt, m_list=None):
    """Modified Allan variance (module docstring) of a uniformly sampled
    series; windows m (whole numbers, 1 <= m <= len(x)//3; default an
    octave ladder). Returns (taus, mvar), taus = m dt."""
    y, dt, ms, ph = _prepare(x, dt, m_list, 3)
    out = np.empty(ms.size)
    for k, m in enumerate(ms):
        d = ph[2 * m:] - 2.0 * ph[m:-m] + ph[:-2 * m]
        c = np.concatenate([[0.0], np.cumsum(d)])
        inner = c[m:] - c[:-m]
        out[k] = np.sum(inner * inner) / (2.0 * m ** 4 * inner.size)
    return ms * dt, out


def hadamard_variance(x, dt, m_list=None):
    """Overlapping Hadamard variance (module docstring); windows m with
    1 <= m <= len(x)//3. Returns (taus, hvar), taus = m dt."""
    y, dt, ms, ph = _prepare(x, dt, m_list, 3)
    out = np.empty(ms.size)
    for k, m in enumerate(ms):
        d = ph[3 * m:] - 3.0 * ph[2 * m:-m] + 3.0 * ph[m:-2 * m] \
            - ph[:-3 * m]
        out[k] = np.sum(d * d) / (6.0 * m * m * d.size)
    return ms * dt, out


def _filter(kind, m):
    """The filter h on y (so that each term is sum_p h_p y_{j+p}) and the
    normalization per term (norm = factor * number of terms)."""
    if kind == "allan":
        h = np.concatenate([-np.ones(m), np.ones(m)]) / m
        return h, 2.0
    if kind == "hadamard":
        h = np.concatenate([np.ones(m), -2.0 * np.ones(m), np.ones(m)])
        return h, 6.0 * m * m
    # modified: sum over i=j..j+m-1 of (x_{i+2m} - 2 x_{i+m} + x_i), each
    # (x_{i+2m} - 2x_{i+m} + x_i) = sum y[i+m..i+2m) - sum y[i..i+m)
    base = np.concatenate([-np.ones(m), np.ones(m)])
    h = np.zeros(3 * m - 1)
    for s in range(m):
        h[s:s + 2 * m] += base
    return h, 2.0 * m ** 4


def _terms(kind, n, m):
    return {"allan": n - 2 * m + 1, "hadamard": n - 3 * m + 1,
            "modified": n - 3 * m + 2}[kind]


def stability_edf(kind: str, n: int, m_list, autocov) -> dict:
    """Exact mean and variance of a stability estimate for stationary
    Gaussian noise with autocovariance `autocov`, and its equivalent
    degrees of freedom (module docstring).

    kind : "allan" (`allan_variance`), "modified" or "hadamard".
    n : number of samples in the series.
    m_list : windows (whole numbers).
    autocov : the autocovariance gamma(l) at lags l = 0, 1, ... (in
        samples): an array of at least n values, or a callable taking an
        integer array of lags. White noise of variance s2 is
        `lambda l: s2 * (l == 0)`; this package's exponentially
        correlated occupation noise sampled every dt is
        `lambda l: var * np.exp(-l * dt / tau)`.

    Returns a dict of arrays over m_list: expected (E[v]), sd (its
    standard deviation) and edf.
    """
    if kind not in _KINDS:
        raise ValueError(f"kind must be one of {_KINDS}")
    n = int(n)
    if n < 4:
        raise ValueError("n must be at least 4")
    lags = np.arange(n)
    g = np.asarray(autocov(lags) if callable(autocov) else autocov,
                   dtype=float).ravel()
    if g.size < n:
        raise ValueError("autocov must give at least n lags")
    g = g[:n]
    if not np.all(np.isfinite(g)) or g[0] <= 0:
        raise ValueError("autocov must be finite with autocov(0) > 0")
    ms = np.asarray(m_list, dtype=float).ravel()
    if ms.size == 0 or np.any(ms != np.round(ms)) or np.any(ms < 1):
        raise ValueError("windows must be whole numbers >= 1")
    ex, sd, edf = [], [], []
    gfull = np.concatenate([g[:0:-1], g])        # lags -(n-1) .. n-1
    for m in ms.astype(int):
        h, factor = _filter(kind, int(m))
        nt = _terms(kind, n, int(m))
        if nt < 1:
            raise ValueError(f"window {m} is too long for {n} samples")
        rh = np.correlate(h, h, mode="full")      # lags -(L-1) .. L-1
        L = h.size
        # c(l) = sum_d r_h(d) gamma(l + d) for l = 0 .. nt-1; the largest
        # lag needed is nt - 1 + L - 1 = n - 1 for all three kinds
        seg = gfull[(n - 1) - (L - 1):(n - 1) + nt + L - 1]
        c = np.correlate(seg, rh, mode="valid")
        norm = factor * nt
        e = nt * c[0] / norm
        w = np.arange(nt - 1, 0, -1)
        var = 2.0 * (nt * c[0] ** 2 + 2.0 * np.sum(w * c[1:] ** 2)) \
            / norm ** 2
        ex.append(e)
        sd.append(np.sqrt(var))
        edf.append(2.0 * e * e / var)
    return {"expected": np.asarray(ex), "sd": np.asarray(sd),
            "edf": np.asarray(edf)}


def stability_interval(value, edf, level: float = 0.6826894921370859):
    """A confidence interval for a stability variance from its estimate
    and equivalent degrees of freedom: edf v / chi2_(edf)(1 - a/2) to
    edf v / chi2_(edf)(a/2), a = 1 - level. Arrays broadcast. Returns
    (low, high) variances."""
    v = np.asarray(value, dtype=float)
    k = np.asarray(edf, dtype=float)
    lev = float(level)
    if not (0.0 < lev < 1.0):
        raise ValueError("level must lie strictly between 0 and 1")
    if np.any(v < 0) or np.any(k <= 0):
        raise ValueError("values must be >= 0 and edf > 0")
    a = 1.0 - lev
    lo = k * v / stats.chi2.ppf(1.0 - a / 2.0, k)
    hi = k * v / stats.chi2.ppf(a / 2.0, k)
    return lo, hi
