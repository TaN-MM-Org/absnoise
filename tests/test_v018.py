"""Tests for 0.18.0: modified Allan and Hadamard variances, and exact
equivalent degrees of freedom and confidence intervals for stability
estimates."""
import numpy as np
import pytest
from scipy import signal

import absnoise
from absnoise.allan import allan_variance
from absnoise.stability import (hadamard_variance, modified_allan_variance,
                                stability_edf, stability_interval)


def test_against_allantools():
    at = pytest.importorskip("allantools")
    y = np.random.default_rng(1).normal(size=3000)
    for m in (1, 3, 10, 100):
        a = modified_allan_variance(y, 0.5, [m])[1][0]
        b = at.mdev(y, rate=2.0, data_type="freq", taus=[m * 0.5])[1][0] ** 2
        c = hadamard_variance(y, 0.5, [m])[1][0]
        d = at.ohdev(y, rate=2.0, data_type="freq", taus=[m * 0.5])[1][0] ** 2
        e = allan_variance(y, 0.5, [m])[1][0]
        f = at.oadev(y, rate=2.0, data_type="freq", taus=[m * 0.5])[1][0] ** 2
        assert abs(a / b - 1) < 1e-12 and abs(c / d - 1) < 1e-12 \
            and abs(e / f - 1) < 1e-12


def test_identities():
    y = np.random.default_rng(2).normal(size=500)
    # m = 1: the modified variance is the Allan variance
    assert abs(modified_allan_variance(y, 1.0, [1])[1][0]
               - allan_variance(y, 1.0, [1])[1][0]) < 1e-14
    # a linear drift of y is invisible to the Hadamard variance
    k = np.arange(600, dtype=float)
    t, h = hadamard_variance(0.3 + 2e-3 * k, 1.0, [1, 5, 50])
    assert np.all(np.abs(h) < 1e-24)
    # ... and gives the Allan variance (c m)^2 / 2
    t, a = allan_variance(2e-3 * k, 1.0, [1, 5, 50])
    assert np.allclose(a, (2e-3 * np.array([1, 5, 50])) ** 2 / 2,
                       rtol=1e-9)
    assert np.allclose(t, [1.0, 5.0, 50.0])


def test_white_noise_expectations():
    # white y of variance s2: E[AVAR] = E[HVAR] = s2 / m exactly
    s2 = 2.5
    for kind in ("allan", "hadamard"):
        r = stability_edf(kind, 400, [1, 3, 20], lambda l: s2 * (l == 0))
        assert np.allclose(r["expected"], s2 / np.array([1, 3, 20]),
                           rtol=1e-12)
    r = stability_edf("modified", 400, [1], lambda l: s2 * (l == 0))
    assert abs(r["expected"][0] - s2) < 1e-12


def _ar1(rng, n_runs, n, tau):
    phi = np.exp(-1.0 / tau)
    e = rng.normal(size=(n_runs, n)) * np.sqrt(1 - phi ** 2)
    e[:, 0] = rng.normal(size=n_runs)
    return signal.lfilter([1.0], [1.0, -phi], e, axis=1)


def test_exact_moments_and_coverage_by_simulation():
    """Exponentially correlated noise (tau = 5 samples), as an Andreev
    occupation sampled every dt = tau/5: the predicted mean and spread of
    each estimator against 2000 seeded series, and the coverage of 90 %
    intervals."""
    rng = np.random.default_rng(3)
    n, tau, ms = 512, 5.0, [1, 4, 16]
    x = _ar1(rng, 2000, n, tau)
    fns = {"allan": allan_variance, "modified": modified_allan_variance,
           "hadamard": hadamard_variance}
    for kind, fn in fns.items():
        th = stability_edf(kind, n, ms, lambda l: np.exp(-l / tau))
        sims = np.array([fn(row, 1.0, ms)[1] for row in x])
        se = th["sd"] / np.sqrt(sims.shape[0])
        assert np.all(np.abs(sims.mean(0) - th["expected"]) < 4 * se), kind
        assert np.all(np.abs(sims.std(0) / th["sd"] - 1) < 0.06), kind
        lo, hi = stability_interval(sims, th["edf"], 0.9)
        cov = np.mean((lo <= th["expected"]) & (th["expected"] <= hi), 0)
        assert np.all((cov > 0.87) & (cov < 0.94)), (kind, cov)


def test_interval_is_exact_for_chi_squared_estimates():
    rng = np.random.default_rng(4)
    for k in (3, 30):
        v = 7.0 * rng.chisquare(k, size=40000) / k
        lo, hi = stability_interval(v, k, 0.8)
        cov = np.mean((lo <= 7.0) & (7.0 <= hi))
        assert abs(cov - 0.8) < 0.01


def test_refusals_and_exports():
    y = np.ones(20)
    with pytest.raises(ValueError, match="len\\(x\\)//3"):
        hadamard_variance(y, 1.0, [7])
    with pytest.raises(ValueError, match="whole number"):
        modified_allan_variance(y, 1.0, [1.5])
    with pytest.raises(ValueError, match="kind"):
        stability_edf("total", 100, [1], lambda l: 1.0 * (l == 0))
    with pytest.raises(ValueError, match="autocov"):
        stability_edf("allan", 100, [1], np.ones(10))
    with pytest.raises(ValueError, match="level"):
        stability_interval(1.0, 5, 1.5)
    for name in ("modified_allan_variance", "hadamard_variance",
                 "stability_edf", "stability_interval"):
        assert name in absnoise.__all__ and hasattr(absnoise, name)
