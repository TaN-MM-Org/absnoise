# Examples

Each example below runs as written, and the output shown is what it
printed with absnoise 0.17.0 (Python 3.13, NumPy 2.5.5, SciPy 1.18.1).
Examples 1 to 15 print the same as with 0.16.0.
Values not taken from the shipped recipes (correlation times,
geometries, noise levels) are illustrative, not measurements.

## 1. A detector budget for a shipped junction

```python
import numpy as np
from absnoise import RECIPES, SensorBudget, H_PLANCK

budget = SensorBudget(RECIPES[1])        # the Ti/Al/Au junction of Jung et al.
T = 0.3 * budget.recipe.Tc               # operating temperature (K)
tauA = 1e-6                              # occupation correlation time (s), illustrative

dT_A, sums = budget.dT_andreev(T, tauA, t=1.0)    # 1 s of averaging
dT_ph = budget.dT_phonon(T, t=1.0)
print(f"T = {T:.3f} K, thermal time tau_th = {budget.tau_th(T) * 1e9:.2f} ns")
print(f"temperature resolution in 1 s: Andreev {dT_A * 1e6:.2f} uK, "
      f"phonon {dT_ph * 1e6:.2f} uK")
print(f"tauA/C_A = {tauA / sums['C_A']:.3e} s K/J, "
      f"tau_th/C_e = {budget.tau_th(T) / budget.Ce(T):.3e} s K/J")

sigE = budget.energy_resolution(T, tauA)
print(f"energy resolution: {sigE:.3e} J "
      f"(the energy of a {sigE / H_PLANCK / 1e9:.0f} GHz photon)")

f = np.array([0.0, 1e7, 1e8])
nep = budget.nep_spectrum(T, tauA, f)
for fi, a, p in zip(f, nep["andreev"], nep["phonon"]):
    print(f"NEP at {fi:.0e} Hz: Andreev {a:.2e}, phonon {p:.2e} W/sqrt(Hz)")
```

```
T = 0.225 K, thermal time tau_th = 0.78 ns
temperature resolution in 1 s: Andreev 40.48 uK, phonon 3.58 uK
tauA/C_A = 1.172e+15 s K/J, tau_th/C_e = 9.145e+12 s K/J
energy resolution: 1.752e-22 J (the energy of a 264 GHz photon)
NEP at 0e+00 Hz: Andreev 6.26e-18, phonon 5.53e-19 W/sqrt(Hz)
NEP at 1e+07 Hz: Andreev 6.27e-18, phonon 5.53e-19 W/sqrt(Hz)
NEP at 1e+08 Hz: Andreev 6.97e-18, phonon 5.53e-19 W/sqrt(Hz)
```

At this operating point the occupation noise, not the phonon noise,
sets the temperature resolution. That matches the criterion stated in
the code: occupation noise dominates when `tauA/C_A` is larger than
`tau_th/C_e`. In the NEP, the phonon part is flat at every frequency
(`sqrt(4 kB T^2 G)`), and the occupation part rises as
`sqrt(1 + (2 pi f tau_th)^2)`. The energy resolution is computed in
closed form over all frequencies (since 0.11.0; 0.10.x printed
1.810e-22 J here, 3.3 % too high, because its numerical integral
stopped at a finite frequency).

## 2. The temperature bound, finite length, and pair processes

```python
import numpy as np
from absnoise import RECIPES, ShortJunction, FiniteLJunction, sigma_spectrum

r = RECIPES[3]                           # Ti/Al(thick): L = 0.3 um, xi = 3.6 um
T = 0.3 * r.Tc

sj = ShortJunction(r)                    # every channel has the same level
sj.calibrate()
achieved, bound, _ = sj.temperature_bound(T, tauA=1e-6, t_int=1.0)
print(f"short-junction model: achieved / bound = {achieved / bound:.6f}")

fl = FiniteLJunction(r)                  # exact levels at the real length
print(f"finite-length model at phi = 1: achieved / bound = "
      f"{fl.saturation_ratio(1.0, T):.4f}")

# pair processes can only shorten the correlation time
for Gp in (0.0, 1.0, 10.0):
    _, S0, var, tau_eff = sigma_spectrum(0.25, 1.0, Gp, np.array([0.0]))
    print(f"Gp = {Gp:4.1f} Gs: tau_eff = {tau_eff:.4f} / Gs")
```

```
short-junction model: achieved / bound = 1.000000
finite-length model at phi = 1: achieved / bound = 1.0392
Gp =  0.0 Gs: tau_eff = 1.0000 / Gs
Gp =  1.0 Gs: tau_eff = 0.7500 / Gs
Gp = 10.0 Gs: tau_eff = 0.3750 / Gs
```

A short junction whose channels all have the same transparency sits
exactly on the bound. At the real length of this junction the levels
move differently with phase, and the resolution is a little worse than
the bound (never better). `sigma_spectrum` shows that pair processes
(two quasiparticles entering or leaving together, at rate `Gp`) can
only shorten the effective correlation time, so the single-quasiparticle
case is the worst one. Here `Gs` is the single-quasiparticle rate.

## 3. Characterize your junction from a critical-current curve

```python
import numpy as np
from absnoise import ic_model, fit_ic_curve, validate_ic_data, SensorBudget

# Synthetic "measurement": 10 temperatures, 1 % noise, fixed seed.
# The true values (illustrative) are Ic0 = 2 uA, Tc = 0.75 K, tau = 0.78.
T = np.linspace(0.05, 0.65, 10)
rng = np.random.default_rng(1)
sigma = 0.02e-6
Ic = ic_model(T, 2.0e-6, 0.75, 0.78) + rng.normal(0.0, sigma, T.size)

print(validate_ic_data(T, Ic))                   # nothing suspicious
print(validate_ic_data(T * 1e3, Ic)["flags"][:2])  # millikelvin typed as kelvin?
fit = fit_ic_curve(T, Ic, sigma_Ic=sigma)
print(f"Ic0 = {fit.Ic0 * 1e6:.3f} +- {fit.sigma['Ic0'] * 1e6:.3f} uA")
print(f"Tc  = {fit.Tc:.4f} +- {fit.sigma['Tc']:.4f} K")
print(f"tau = {fit.tau:.3f} +- {fit.sigma['tau']:.3f}")
print(f"chi2 = {fit.chi2:.2f} for {fit.chi2_dof} degrees of freedom")

# Package the fit (plus your own measured geometry) for the budgets.
rec = fit.to_recipe(name="my junction", label="mine", xi=5e-6,
                    L=0.2e-6, W=2e-6, Vbg=30.0, Rn=50.0)
b = SensorBudget(rec)
print(f"Josephson inductance at 0.2 K: {b.LJ(0.2) * 1e9:.3f} nH")
```

```
{'n_points': 10, 'flags': []}
[(0, 'T_large', 50.0), (1, 'T_large', 116.66666666666667)]
Ic0 = 2.007 +- 0.012 uA
Tc  = 0.7530 +- 0.0057 K
tau = 0.794 +- 0.032
chi2 = 3.79 for 7 degrees of freedom
Josephson inductance at 0.2 K: 0.226 nH
```

`fit_ic_curve` fits the package's own short-junction model for three
numbers: `Ic0` (the critical current at zero temperature), `Tc` and
`tau`. The error bars are the standard linearized estimate at the
solution (from the slopes of the model at the best fit; accurate when
the errors are small). `chi2` is given when you pass measurement
errors; a value near the number of degrees of freedom (the number of
points minus the three fitted numbers) means model and errors are
consistent. `validate_ic_data` never rescales anything: it returns flags
for values that look like a unit mix-up (above 30 K, or above 1 mA, by
default). `to_recipe` needs your measured geometry, because an Ic(T)
curve does not determine it.

## 4. Plan the measurements before the cooldown

```python
import numpy as np
from absnoise import (plan_ic_measurement, design_ic_temperatures,
                      psd_band_for_tau, plan_psd_measurement,
                      averages_for_tau)

# Expected junction (illustrative): Ic0 = 2 uA, Tc = 0.75 K, tau = 0.78.
Ic0, Tc, tau = 2.0e-6, 0.75, 0.78
sig = 0.02e-6                                  # expected error per point (A)

for top in (0.2, 0.65):                        # highest temperature reached (K)
    T = np.linspace(0.05, top, 8)
    p = plan_ic_measurement(T, sig, Ic0, Tc, tau)
    print(f"run up to {top} K: sigma(Tc) = {p['sigma']['Tc'] * 1e3:.1f} mK, "
          f"covers_tc_knee = {p['covers_tc_knee']}")

cand = np.linspace(0.03, 0.70, 15)             # temperatures the fridge can hold
pick = design_ic_temperatures(cand, 5, sig, Ic0, Tc, tau)
print("measure at:", np.round(np.sort(cand[pick["indices"]]), 3), "K")

f_lo, f_hi, f_knee = psd_band_for_tau(3e-4)    # expect tau near 0.3 ms
print(f"PSD band {f_lo:.1f} to {f_hi:.0f} Hz (knee {f_knee:.0f} Hz)")
f = np.geomspace(f_lo, f_hi, 48)
plan = plan_psd_measurement(f, 64, S0=1e-3, tau_s=3e-4, floor=1e-5)
print(f"64 averages: sigma(tau) = {plan['sigma']['tau_s'] * 1e6:.2f} us")
n, _ = averages_for_tau(3e-6, f, S0=1e-3, tau_s=3e-4, floor=1e-5)
print(f"averages needed for sigma(tau) <= 3 us: {n}")
```

```
run up to 0.2 K: sigma(Tc) = 1031.1 mK, covers_tc_knee = False
run up to 0.65 K: sigma(Tc) = 6.1 mK, covers_tc_knee = True
measure at: [0.03  0.078 0.365 0.413 0.7  ] K
PSD band 132.6 to 2122 Hz (knee 531 Hz)
64 averages: sigma(tau) = 15.56 us
averages needed for sigma(tau) <= 3 us: 1709
```

The planned error bars are the same matrix the fit reports, computed
from the package's own model before any data exist. A run that stays
far below `Tc` barely feels `Tc`; the plan flags this as
`covers_tc_knee = False` (the fit warns about the same case).
`design_ic_temperatures` picks the most informative temperatures one at
a time (a greedy method, not a proof of the best set).
`psd_band_for_tau` returns a band from `f_knee/4` to `4 f_knee` that
satisfies the rules `fit_telegraph_psd` enforces. Error bars fall as
`sqrt(psi'(n_avg))`, which is close to `1/sqrt(n_avg)` for many
averages (see [Example 8](#8-a-noise-spectrum-with-few-averages)), and
`averages_for_tau` inverts that. (0.10.x used `1/sqrt(n_avg)` and
printed 15.50 us and 1708.)

## 5. Occupation noise from a spectrum, and the Allan variance

```python
import numpy as np
from absnoise import (telegraph_traces, psd_single_sided, fit_telegraph_psd,
                      allan_variance, avar_exponential)

# Simulated occupation noise: 64 channels, f = 0.3, tau = 0.2 ms, 5 us steps.
rng = np.random.default_rng(0)
f_occ, tau, dt = 0.3, 2e-4, 5e-6
tr = telegraph_traces(f_occ, tau, dt, 40000, 64, rng)

# Channel-averaged periodogram, then averaged into 40 log-spaced bins.
S = np.mean([psd_single_sided(tr[:, c].astype(float), dt)[1]
             for c in range(64)], axis=0)[1:]
fr = np.fft.rfftfreq(40000, dt)[1:]
edges = np.geomspace(fr[0], fr[-1], 41)
fb, Sb = [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (fr >= lo) & (fr < hi)
    if m.sum() >= 3:
        fb.append(fr[m].mean())
        Sb.append(S[m].mean())

fit = fit_telegraph_psd(np.array(fb), np.array(Sb))
print(f"fitted tau = {fit.tau_s * 1e6:.0f} +- {fit.sigma['tau_s'] * 1e6:.0f} us "
      f"(true {tau * 1e6:.0f} us)")
print(f"variance under the fitted Lorentzian {fit.variance:.4f}, "
      f"trace variance {tr.astype(float).var():.4f}")

# Allan variance of the 64-channel sum against the closed form.
x = tr.astype(float).sum(axis=1)
taus, avar = allan_variance(x, dt, m_list=[20, 80, 320])
closed = avar_exponential(64 * f_occ * (1 - f_occ), tau, taus)
for T, a, c in zip(taus, avar, closed):
    print(f"T = {T * 1e3:.1f} ms: measured {a:.2e}, closed form {c:.2e}")
```

```
fitted tau = 201 +- 2 us (true 200 us)
variance under the fitted Lorentzian 0.2116, trace variance 0.2107
T = 0.1 ms: measured 3.12e+00, closed form 3.13e+00
T = 0.4 ms: measured 5.17e+00, closed form 5.12e+00
T = 1.6 ms: measured 2.33e+00, closed form 2.73e+00
```

`fit_telegraph_psd` fits `S0 / (1 + (2 pi f tau)^2) + floor` in
logarithmic units. The variance under the fitted Lorentzian,
`S0/(4 tau)`, is compared here with the variance of the simulated
traces. The Allan variance of the simulated signal follows the closed
form `avar_exponential`; the longest window has the fewest independent
samples and scatters most (the test suite checks agreement within 12 %
on a longer record).

## 6. Decode a noisy readout trace, with error bars

```python
import os, tempfile
import numpy as np
from absnoise import telegraph_traces, save_trace_csv, load_trace_csv, fit_hmm

# A simulated readout: occupation f = 0.3, tau = 1 ms, sampled every 50 us,
# with Gaussian readout noise 0.3 (levels 0 and 1). Illustrative values.
rng = np.random.default_rng(0)
dt = 5e-5
n = telegraph_traces(0.3, 1e-3, dt, 20000, 1, rng)[:, 0]
y = n + rng.normal(0.0, 0.3, n.size)

path = os.path.join(tempfile.mkdtemp(), "readout.csv")
save_trace_csv(path, dt, y)              # header t_s,y
dt2, y2 = load_trace_csv(path)           # refuses a non-uniform time grid

model, logliks = fit_hmm(y2)
f_hat, tau_hat = model.rates(dt2)
err = model.uncertainties(y2, dt2)["sigma"]
print(f"f = {f_hat:.3f} +- {err['f']:.3f}, "
      f"tau = {tau_hat * 1e3:.3f} +- {err['tauA'] * 1e3:.3f} ms")
print(f"levels {model.means[0]:.3f} and {model.means[1]:.3f}, "
      f"noise {model.sigma:.3f}, EM iterations: {len(logliks)}")
path_hat = model.viterbi(y2)
print(f"samples decoded correctly: {(path_hat == n).mean() * 100:.2f} %")

# The same process read out only every 0.5 ms (half of tau):
m = telegraph_traces(0.3, 1e-3, 5e-4, 20000, 1, rng)[:, 0]
coarse, _ = fit_hmm(m + rng.normal(0.0, 0.3, m.size))
print(f"sampled every 0.5 ms: tau = {coarse.rates(5e-4)[1] * 1e3:.3f} ms "
      f"(first-order formula of 0.10: "
      f"{5e-4 / (coarse.p_up + coarse.p_dn) * 1e3:.3f} ms)")
```

```
f = 0.290 +- 0.020, tau = 0.993 +- 0.056 ms
levels -0.001 and 1.003, noise 0.302, EM iterations: 6
samples decoded correctly: 99.70 %
sampled every 0.5 ms: tau = 1.014 ms (first-order formula of 0.10: 1.284 ms)
```

`fit_hmm` finds the occupation fraction, the correlation time, the two
readout levels and the noise from the trace alone, by
expectation-maximization (a standard method that improves the
estimates step by step until they stop changing). `viterbi` gives the most probable filled/empty
sequence and `posterior` the probability of "filled" at every sample.
The trace goes through the documented file format (`t_s,y`) on the way.

`uncertainties` (new in 0.11.0) gives one-standard-deviation error
bars. They come from how sharply the likelihood (the probability of
the recorded trace under the model) falls off around the best fit:
the standard large-sample estimate, good when the trace holds many
flips. Here the fitted `f` is 0.47 error bars and `tau` 0.12 error
bars away from the true values (0.3 and 1 ms).

The last lines read the same process only every 0.5 ms. Since 0.11.0
the decoder treats the samples as snapshots of a process that runs
in continuous time, which is exact for any sampling interval. The
0.10.x conversion was correct only for samples much closer together
than `tau`, and here it would have reported 1.284 ms instead of
1.014 ms.

## 7. A single photon: matched design, click, and a refusal

```python
from absnoise import (matched_Tc, matched_recipe, SensorBudget, click_template,
                      click_monte_carlo, two_temperature_click, H_PLANCK)

T0 = 0.05                                 # bath temperature (K)
print(f"matched junction Tc for T0 = 50 mK: {matched_Tc(T0):.4f} K")
b = SensorBudget(matched_recipe(T0, W=5.3e-6, L=0.5e-6))   # illustrative geometry
E = H_PLANCK * 26e9                       # one 26 GHz photon

tpl = click_template(b, E, tauA=1e-7, T0=T0)
print(f"peak electron temperature {tpl['Te_peak'] * 1e3:.1f} mK, "
      f"occupation dip {(1 - tpl['ms'].min() / tpl['m0']) * 100:.1f} %")

mc = click_monte_carlo(b, E, tauA=1e-7, T0=T0, n_trials=200, seed=3)
print(f"Monte Carlo: SNR {mc['snr']:.1f}, efficiency {mc['efficiency']:.2f}, "
      f"dark fraction {mc['dark_fraction']:.2f}")

try:
    two_temperature_click(b, E, 1e-7, T0)        # no phonon parameters given
except ValueError as err:
    print("refused:", err)
```

```
matched junction Tc for T0 = 50 mK: 0.0776 K
peak electron temperature 121.8 mK, occupation dip 1.5 %
Monte Carlo: SNR 1.9, efficiency 0.82, dark fraction 0.21
refused: c_ph, kappa_pb and delta_pb carry no vetted defaults: the phonon heat capacity and boundary escape law of a real stack are measurements of that stack. Supply all three from your device's thermal characterization (or a cited equivalent stack).
```

`matched_Tc` chooses the junction `Tc` so that the gap at the operating
temperature is `2.3994 kB T0` (the `MATCHED_RATIO` in the code).
`click_template` follows the electron temperature and the occupations
after the photon is absorbed, without noise; `click_monte_carlo` adds
occupation, phonon and readout noise and detects clicks with a matched
filter. Its numbers are statistics-limited; the tests only check
ordering relations. `two_temperature_click` also lets the local phonons
heat up, but it has no default phonon parameters and refuses to run
without them.

## 8. A noise spectrum with few averages

```python
import numpy as np
from absnoise import (telegraph_traces, psd_single_sided, fit_telegraph_psd)

# One long simulated record: 16 channels summed, f = 0.3, tau = 0.2 ms,
# 5 us steps (illustrative values).
rng = np.random.default_rng(4)
f_occ, tau, dt = 0.3, 2e-4, 5e-6
x = telegraph_traces(f_occ, tau, dt, 4 * 2**15, 16, rng).sum(axis=1)

# Cut it into 4 segments and average their periodograms: n_avg = 4.
segs = x.reshape(4, -1).astype(float)
fr = np.fft.rfftfreq(segs.shape[1], dt)
S = np.mean([psd_single_sided(s, dt)[1] for s in segs], axis=0)
keep = np.arange(1, 3000)                    # every bin up to 18 kHz
f_b, S_b = fr[keep], S[keep]

S0_true = 4 * 16 * f_occ * (1 - f_occ) * tau
plain = fit_telegraph_psd(f_b, S_b)
told = fit_telegraph_psd(f_b, S_b, n_avg=4)
print(f"true S0 = {S0_true:.3e}")
print(f"n_avg not given: S0 = {plain.S0:.3e}, tau = {plain.tau_s * 1e6:.0f} us")
print(f"n_avg = 4:       S0 = {told.S0:.3e} +- {told.sigma['S0']:.1e}, "
      f"tau = {told.tau_s * 1e6:.0f} +- {told.sigma['tau_s'] * 1e6:.0f} us")
print(f"chi2 = {told.chi2:.1f} for {told.chi2_dof} degrees of freedom")
```

```
true S0 = 2.688e-03
n_avg not given: S0 = 2.473e-03, tau = 206 us
n_avg = 4:       S0 = 2.816e-03 +- 1.6e-04, tau = 206 +- 6 us
chi2 = 2961.5 for 2996 degrees of freedom
```

A periodogram scatters a lot, and its logarithm (which the fit uses)
is on average too low: for an average of `n` periodograms by
`psi(n) - ln n`, where `psi` is the digamma function (a standard
special function; `psi'`, the trigamma function, is its derivative
and gives the scatter). For `n = 4` that makes S0 and the floor 12 %
too low. Given `n_avg`, the fit (since 0.11.0) removes this offset
and uses the exact scatter, so `chi2` close to the degrees of freedom
confirms the noise model. `tau` does not depend on the offset. Here
the uncorrected S0 lies 1.3 error bars below the true value and the
corrected one 0.8 error bars above it; with fewer averages the offset
is larger (44 % for `n_avg = 1`). `n_avg` must be the number of
independent periodograms behind every point: do not also average
neighboring frequencies, or pass that larger number.

## 9. Error bars on the budget from your Ic(T) fit

```python
import numpy as np
from absnoise import ic_model, fit_ic_curve, SensorBudget

# The synthetic Ic(T) measurement of Example 3, fitted the same way.
T = np.linspace(0.05, 0.65, 10)
rng = np.random.default_rng(1)
sigma = 0.02e-6
Ic = ic_model(T, 2.0e-6, 0.75, 0.78) + rng.normal(0.0, sigma, T.size)
fit = fit_ic_curve(T, Ic, sigma_Ic=sigma)

geometry = dict(xi=5e-6, L=0.2e-6, W=2e-6, Vbg=30.0, Rn=50.0)  # yours
T_op, tauA = 0.2, 1e-6                     # operating point (illustrative)

lj = fit.propagate(lambda r: SensorBudget(r).LJ(T_op), **geometry)
print(f"L_J = {lj['value'] * 1e9:.4f} +- {lj['sigma'] * 1e9:.4f} nH")
dT = fit.propagate(lambda r: SensorBudget(r).dT_andreev(T_op, tauA, 1.0)[0],
                   **geometry)
print(f"Andreev resolution in 1 s: {dT['value'] * 1e6:.2f} "
      f"+- {dT['sigma'] * 1e6:.2f} uK")
sE = fit.propagate(lambda r: SensorBudget(r).energy_resolution(T_op, tauA),
                   **geometry)
print(f"energy resolution: {sE['value']:.3e} +- {sE['sigma']:.1e} J "
      f"(nonlinearity {sE['nonlinearity']:.3f})")

try:                                       # 10 mK below the fitted Tc
    fit.propagate(lambda r: SensorBudget(r).LJ(0.743), **geometry)
except ValueError as err:
    print("refused:", err)
```

```
L_J = 0.2264 +- 0.0046 nH
Andreev resolution in 1 s: 44.23 +- 0.79 uK
energy resolution: 1.782e-22 +- 3.2e-24 J (nonlinearity 0.007)
refused: func is too nonlinear over the fit's error bars: the second-order change over one standard deviation is 0.387 times the first-order error bar (limit 0.1). A first-order error bar would mislead; sample (Ic0, Tc, tau) from `cov` and look at the spread of func instead
```

`propagate` (new in 0.12.0) carries the error bars of the Ic(T) fit
into any number the package computes from the fitted junction. You
pass a function of a `Recipe` and your measured geometry. The geometry
stays fixed; only `Ic0`, `Tc` and `tau` vary. The method moves the
three parameters by one standard deviation, in both directions, along
each principal direction of the fit's covariance, and combines the
changes of the result. For a result that depends linearly on the
parameters, this is exactly the usual first-order error bar. The tests
check it against that exact result, against a quadratic closed form,
and against 400 parameter sets drawn at random from the covariance.

`nonlinearity` is the second-order change over one standard deviation,
in units of the error bar. Above 0.1 (the default limit) the call is
refused, because one error bar would then hide a skewed or shifted
spread. Here that happens 10 mK below the fitted `Tc`, where `L_J`
rises steeply. The phonon parameters (`sigma`, `delta`) and the
readout settings of `SensorBudget` carry no error bars here; only the
fit's do.

## 10. Is the readout trace a single-rate telegraph process?

```python
import numpy as np
from absnoise import telegraph_traces, fit_hmm, markov_dwell_test

rng = np.random.default_rng(2)
dt = 5e-5                                  # 50 us samples, noise 0.3

# A Markov occupation: f = 0.3, tau = 1 ms (illustrative values).
n = telegraph_traces(0.3, 1e-3, dt, 20000, 1, rng)[:, 0]
y = n + rng.normal(0.0, 0.3, n.size)
model, _ = fit_hmm(y)
res = markov_dwell_test(y, model, n_boot=500, seed=0)
print(f"Markov trace:    p = {res['p_value']:.2f}, dispersion "
      f"{res['dispersion'][0]:.2f} (empty), {res['dispersion'][1]:.2f} (filled)")

# Filled stays with two time scales: 0.25 ms or 3 ms, equal odds.
parts, s = [], 0
while sum(len(p) for p in parts) < 20000:
    mean = 47 if s == 0 else (5 if rng.random() < 0.5 else 60)
    parts.append(np.full(rng.geometric(1 / mean), s))
    s ^= 1
n2 = np.concatenate(parts)[:20000]
y2 = n2 + rng.normal(0.0, 0.3, n2.size)
model2, _ = fit_hmm(y2)
res2 = markov_dwell_test(y2, model2, n_boot=500, seed=0)
print(f"two time scales: p = {res2['p_value']:.3f}, dispersion "
      f"{res2['dispersion'][0]:.2f} (empty), {res2['dispersion'][1]:.2f} (filled)")
print("complete stays:", res2["n_dwells"])
```

```
Markov trace:    p = 0.50, dispersion 0.96 (empty), 1.11 (filled)
two time scales: p = 0.008, dispersion 0.87 (empty), 2.09 (filled)
complete stays: {0: 207, 1: 207}
```

`fit_hmm` assumes one Markov process: every stay in a state ends with
the same probability per sample, so the stays follow an exponential
law (geometric, counted in samples) with one correlation time. Several
trap states, slow drifts of the rates or a dead time break this, and
then the fitted `f` and `tau` describe no single process.
`markov_dwell_test` (new in 0.12.0) decodes the trace with `viterbi`,
measures every complete stay, and computes the dispersion index
`var / (mean (mean - 1))` of the stay lengths in samples, which is 1
for a geometric law. It compares this number with 500 traces simulated
from the fitted model and decoded in the same way, so decoding errors
(short stays missed in the noise) affect data and reference alike.

In the first trace nothing is found (p = 0.50). In the second, the
filled stays are far too spread out (dispersion 2.09), and the test
rejects the single-rate model. 0.008 is the smallest p-value that 500
simulated traces can give (4/501); ask for more if you need to resolve
smaller values. A large p-value means that no departure was found, not
that the model is proven. `dwell_times` returns the stays themselves,
for a histogram.

## 11. Josephson inductance and Kerr term of a finite-length junction

```python
import numpy as np
from absnoise import RECIPES, JunctionModel, junction_properties, gap_bcs
from absnoise.constants import HBAR, E_CHARGE

r = RECIPES[1]                               # Ti/Al/Au: L = 0.2 um, xi = 5.1 um
out = junction_properties(r, np.array([0.02, 0.225]))
for T, Ic, a1, a3 in zip(out["T"], out["Ic"], out["dIdphi0"], out["a3"]):
    LJ = HBAR / (2 * E_CHARGE) / a1          # Josephson inductance at phi = 0
    print(f"T = {T:.3f} K: Ic = {Ic * 1e6:.3f} uA, L_J = {LJ * 1e9:.4f} nH, "
          f"a3/a1 = {a3 / a1:.4f}")

# the current at phi = pi/2, calculated two independent ways
m = JunctionModel(r)                         # 121 phases; m.phis[60] = pi/2
m.Delta = gap_bcs(0.225, r.Tc, r.Delta)
I_levels = m.current_phase(0.225)[60]        # bound levels + continuum
I_sum = m.cpr_matsubara(0.225, m.phis[60])   # Matsubara sum
print(f"I(pi/2): levels + continuum {I_levels * 1e6:.5f} uA, "
      f"Matsubara sum {I_sum * 1e6:.5f} uA (scale 1)")
```

```
T = 0.020 K: Ic = 2.110 uA, L_J = 0.2196 nH, a3/a1 = -0.0594
T = 0.225 K: Ic = 2.007 uA, L_J = 0.2220 nH, a3/a1 = -0.0640
I(pi/2): levels + continuum 3.67599 uA, Matsubara sum 3.67775 uA (scale 1)
```

The full model of a recipe (`JunctionModel`) counts every transverse
channel at its real length, with the states above the gap (the
continuum). Since 0.13.0 the slope `a1 = I'(0)`, which sets the
Josephson inductance `L_J = (hbar/2e) / a1`, and the cubic term `a3`
of the current-phase relation `I = a1 phi + a3 phi^3 + ...` are exact
for this model (`cpr_series`). They come from the free energy written
as a sum over Matsubara frequencies (P. W. Brouwer and C. W. J.
Beenakker, Chaos, Solitons & Fractals 8, 1249 (1997), Eqs. (6) and (8)). That
sum needs no level search and does not split bound levels from the
continuum, so it stays accurate near zero phase, where bound levels
leave the gap and the two parts nearly cancel. `cpr_matsubara` gives
the whole current-phase relation the same way. The last line compares
it with the level-based `current_phase` at `phi = pi/2`; the two
calculations differ by 5e-4, the size of the energy and phase grid
errors of `current_phase`. 0.12.1 fitted `a1` and `a3` to the
level-based current and printed `a3/a1 = -0.0679` at 0.225 K here (6 %
off) and `L_J = 0.2198 nH` at 20 mK; its `JunctionModel.dIdphi0` was
57 % low for this recipe (see the corrections below).

## 12. The electron-phonon cooling law from a heating curve

```python
import numpy as np
from absnoise import RECIPES, SensorBudget, ep_temperature, fit_ep_coupling

r = RECIPES[1]                               # Ti/Al/Au, area 0.2 um x 1.8 um
P = np.concatenate([[0.0, 0.0], np.geomspace(1e-17, 3e-14, 12)])  # heater (W)
rng = np.random.default_rng(5)               # illustrative "measurement":
Te = ep_temperature(P, 0.03, r.area, 2.5, 3.0) + rng.normal(0.0, 1e-3, P.size)

fit = fit_ep_coupling(P, Te, r.area, Tp_K=0.03, sigma_Te=1e-3, fit_Tp=True)
print(f"Sigma = {fit.Sigma:.2f} +- {fit.sigma['Sigma']:.2f} W m^-2 K^-delta, "
      f"delta = {fit.delta:.3f} +- {fit.sigma['delta']:.3f}, "
      f"Tp = {fit.Tp * 1e3:.1f} +- {fit.sigma['Tp'] * 1e3:.1f} mK")
print(f"chi2 = {fit.chi2:.1f} for {fit.chi2_dof} degrees of freedom")

T = 0.225                                    # operating temperature (K)
G = fit.propagate(lambda s, d: SensorBudget(r, sigma=s, delta=d).Gep(T))
print(f"G_ep at {T} K: {G['value'] * 1e15:.1f} +- {G['sigma'] * 1e15:.1f} fW/K")

low = fit_ep_coupling(P[:5], Te[:5], r.area, Tp_K=0.03, sigma_Te=1e-3)
print(f"five lowest powers only: delta = {low.delta:.1f} +- {low.sigma['delta']:.1f}")
```

```
Sigma = 2.50 +- 0.06 W m^-2 K^-delta, delta = 3.002 +- 0.015, Tp = 29.5 +- 0.6 mK
chi2 = 12.0 for 11 degrees of freedom
G_ep at 0.225 K: 136.2 +- 1.0 fW/K
five lowest powers only: delta = 2.1 +- 1.5
```

Every detector number of `SensorBudget` depends on the cooling law
`P = Sigma A (Te^delta - Tp^delta)`, whose default (`Sigma = 2.0`,
`delta = 3`) follows Lee et al. `fit_ep_coupling` (new in 0.13.0)
measures it on your own device, the way Lee et al. did: from the
electron temperature at several heater powers. It fits `Te` (the
measured quantity) with the closed form
`Te = (Tp^delta + P / (Sigma A))^(1/delta)`, can fit the bath
temperature too, and gives error bars and a chi-square. `propagate`
carries them into any number computed from `(Sigma, delta)`, as
`IcFit.propagate` does for the Ic(T) fit. The last line shows why the
heating range matters: close to the bath the law is nearly linear, and
only the conductance `G` is determined, not `Sigma` and `delta`
apart. The fit warns when every point stays within 10 % of the bath
(in `Te^delta`), and refuses when the exponent runs to the end of its
search range (1 to 8) or the parameters cannot be told apart.

## 13. How much readout bandwidth does the energy resolution need?

```python
from absnoise import RECIPES, SensorBudget

b = SensorBudget(RECIPES[1])                 # Ti/Al/Au
T, tauA = 0.225, 1e-6                        # operating point (illustrative)
S_ro = 5e-15                                 # white readout floor of y (1/Hz)

ideal = b.energy_resolution(T, tauA, S_ro_y=S_ro)
print(f"unlimited band: sigma_E = {ideal:.3e} J")
for f_max in (1e5, 1e6, 1e7, 1e8):           # readout bandwidth (Hz)
    s = b.energy_resolution(T, tauA, S_ro_y=S_ro, f_max=f_max)
    print(f"f_max = {f_max:.0e} Hz: sigma_E = {s:.3e} J ({s / ideal:.3f} x)")
for floor in (S_ro, 0.0):
    f_bw = b.bandwidth_for_resolution(T, tauA, factor=1.1, S_ro_y=floor)
    print(f"bandwidth for 1.1 x the unlimited value, floor {floor:.0e}: "
          f"{f_bw / 1e6:.2f} MHz")
```

```
unlimited band: sigma_E = 2.629e-21 J
f_max = 1e+05 Hz: sigma_E = 1.010e-20 J (3.842 x)
f_max = 1e+06 Hz: sigma_E = 3.639e-21 J (1.384 x)
f_max = 1e+07 Hz: sigma_E = 2.705e-21 J (1.029 x)
f_max = 1e+08 Hz: sigma_E = 2.633e-21 J (1.001 x)
bandwidth for 1.1 x the unlimited value, floor 5e-15: 3.29 MHz
bandwidth for 1.1 x the unlimited value, floor 0e+00: 732.60 MHz
```

`energy_resolution` assumes a matched filter that uses every
frequency. A real readout passes only a band: the resonator
linewidth, the amplifier or the digitizer. With `f_max` (new in
0.14.0) the filter uses only the frequencies from 0 to `f_max`, as an
ideal low-pass readout allows, and the integral
`sigma_E^-2 = 4 int_0^f_max df / NEP^2` still has a closed form.
`bandwidth_for_resolution` returns the bandwidth at which the
resolution comes within a chosen factor of the unlimited value. A
readout floor makes the highest frequencies worthless, so it lowers
the bandwidth you need: 3.3 MHz here with the floor, against 733 MHz
without it, where the thermal time of 0.78 ns sets the scale. The
tests compare the closed form with numerical integration of the NEP
of `nep_spectrum`.

## 14. The exact critical current of the full model

```python
from absnoise import RECIPES, JunctionModel

m = JunctionModel(RECIPES[1])                # Ti/Al/Au, full model, scale 1
Ic_grid = m.Ic(0.02)                         # maximum on the phase grid
Ic_exact, phi_c = m.Ic_matsubara(0.02, return_phase=True)
print(f"Ic(20 mK), scale 1: phase grid {Ic_grid * 1e6:.5f} uA, "
      f"exact {Ic_exact * 1e6:.5f} uA at phi = {phi_c:.4f} rad "
      f"({(Ic_grid / Ic_exact - 1) * 1e4:.1f}e-4)")
scale = m.calibrate(method="matsubara")      # exact Ic(20 mK) = measured Ic20
print(f"scale {scale:.6f} (levels: {RECIPES[1].Ic20 / Ic_grid:.6f}), "
      f"Ic(20 mK) = {m.Ic_matsubara(0.02) * 1e6:.4f} uA")
```

```
Ic(20 mK), scale 1: phase grid 4.07482 uA, exact 4.07668 uA at phi = 1.9698 rad (-4.5e-4)
scale 0.517578 (levels: 0.517814), Ic(20 mK) = 2.1100 uA
```

`JunctionModel.Ic` takes the largest value of `current_phase` on its
phase grid, and `calibrate` scales the model so that this value at
20 mK equals the measured `Ic20`. `Ic_matsubara` (new in 0.14.0)
finds the maximum of the Matsubara-sum current instead (no energy or
phase grid; see Example 11), and `calibrate(method="matsubara")` uses
it. For Ti/Al/Au the two differ by 4.5e-4. For MoRe the level-based
current scatters by up to 3 % between neighboring grid phases near its
maximum, and its `Ic` lies 1.7 % above the exact maximum. Since 0.15.0
the exact maximum is the default of `calibrate` and of
`junction_properties`, so a calibrated model reproduces the measured
`Ic20` exactly. `method="levels"` gives the calibrations of earlier
releases.

## 15. A trace sampled not much faster than it flips

```python
import numpy as np
from absnoise import (telegraph_traces, psd_single_sided, fit_telegraph_psd,
                      allan_variance, avar_exponential)

# 8 occupations summed, f = 0.3, tau = 1 ms, sampled every 0.25 ms
# (a quarter of tau; illustrative values), cut into 32 segments.
rng = np.random.default_rng(0)
f_occ, tau, dt = 0.3, 1e-3, 2.5e-4
x = telegraph_traces(f_occ, tau, dt, 32 * 2048, 8, rng).sum(axis=1)
x = x.astype(float)

S = np.mean([psd_single_sided(s, dt)[1] for s in x.reshape(32, -1)],
            axis=0)[1:-1]
f = np.fft.rfftfreq(2048, dt)[1:-1]      # every bin below the Nyquist frequency
for label, kw in (("Lorentzian, floor fitted", {}),
                  ("Lorentzian, no floor    ", dict(fit_floor=False)),
                  ("sampled (dt), no floor  ", dict(fit_floor=False, dt=dt))):
    fit = fit_telegraph_psd(f, S, n_avg=32, **kw)
    print(f"{label}: tau = {fit.tau_s * 1e3:.3f} +- "
          f"{fit.sigma['tau_s'] * 1e3:.3f} ms, "
          f"chi2 = {fit.chi2:.0f} for {fit.chi2_dof} dof")

var = 8 * f_occ * (1 - f_occ)
taus, avar = allan_variance(x, dt, m_list=[1, 2, 8])
cont = avar_exponential(var, tau, taus)
samp = avar_exponential(var, tau, taus, dt=dt)
for T, a, c, s in zip(taus, avar, cont, samp):
    print(f"T = {T * 1e3:.2f} ms: measured {a:.3f}, "
          f"continuous {c:.3f}, sampled {s:.3f}")
```

```
Lorentzian, floor fitted: tau = 1.053 +- 0.017 ms, chi2 = 1056 for 1020 dof
Lorentzian, no floor    : tau = 0.713 +- 0.008 ms, chi2 = 2722 for 1021 dof
sampled (dt), no floor  : tau = 0.993 +- 0.013 ms, chi2 = 1019 for 1021 dof
T = 0.25 ms: measured 0.372, continuous 0.233, sampled 0.372
T = 0.50 ms: measured 0.457, continuous 0.391, sampled 0.459
T = 2.00 ms: measured 0.664, continuous 0.640, sampled 0.654
```

A recorded trace holds samples, not the continuous signal. The noise
above the Nyquist frequency (2 kHz here) folds back into the spectrum
of the samples, which at 2 kHz is 2.5 times the Lorentzian. Without
`dt`, `fit_telegraph_psd` fits the Lorentzian: here it puts `tau` 5 %
too long when the floor takes up the folded noise, and 29 % too short
without a floor (with a chi2 far above the degrees of freedom). With
`dt` (new in 0.16.0) it fits the exact spectrum of the sampled
process, the Lorentzian summed over all its folded copies (see
`telegraph_psd_model`). Then `tau` lies 0.5 error bars from the true
1 ms and chi2 matches the degrees of freedom. Over 40 such records the
tests find the plain fit with a floor 4 % long on average, and the
sampled fit without a bias.

The Allan variance has the same issue for short windows.
`allan_variance` averages whole samples, and for a window of one or
two samples its expectation differs from the continuous-time closed
form (0.372 against 0.233 here). `avar_exponential(..., dt=dt)` (new
in 0.16.0) gives the expectation for samples taken every `dt`. For
long windows the two agree: Example 5 uses windows of 20 samples and
more, where they differ by less than 0.2 %. Both sampled formulas
assume that each sample is the value of the signal at one instant, as
in `telegraph_traces`. A readout that averages over each sample
interval, or filters the signal before sampling, has a different
spectrum; Example 16 covers a readout that averages.

## 16. A readout that averages, and short records

```python
import numpy as np
from absnoise import (telegraph_traces, psd_single_sided, fit_telegraph_psd,
                      allan_variance, avar_exponential)

# An integrating readout: each sample is the mean of the signal over its
# own interval dt. Simulated by averaging a 64 times finer trace
# (8 channels, f = 0.3, tau = 1 ms, dt = tau/4; illustrative values).
rng = np.random.default_rng(1)
f_occ, tau, dt = 0.3, 1e-3, 2.5e-4
fine = telegraph_traces(f_occ, tau, dt / 64, 32 * 1024 * 64, 8, rng)
y = fine.sum(axis=1).reshape(-1, 64).mean(axis=1)

S = np.mean([psd_single_sided(s, dt)[1] for s in y.reshape(32, -1)],
            axis=0)[1:-1]
f = np.fft.rfftfreq(1024, dt)[1:-1]
for samp, n_rec in (("instant", None), ("average", None), ("average", 1024)):
    fit = fit_telegraph_psd(f, S, fit_floor=False, n_avg=32, dt=dt,
                            sampling=samp, n_record=n_rec)
    print(f"{samp}, n_record={n_rec!s:4}: tau = {fit.tau_s * 1e3:.3f} "
          f"+- {fit.sigma['tau_s'] * 1e3:.3f} ms, chi2 = {fit.chi2:.0f} "
          f"for {fit.chi2_dof} dof")

var = 8 * f_occ * (1 - f_occ)
taus, avar = allan_variance(y, dt, m_list=[1, 4])
for T, a in zip(taus, avar):
    avg = avar_exponential(var, tau, T, dt=dt, sampling="average")
    ins = avar_exponential(var, tau, T, dt=dt)
    print(f"Allan variance at {T * 1e3:.2f} ms: measured {a:.4f}, "
          f"averaging readout {avg:.4f}, instantaneous samples {ins:.4f}")

# Short segments: 400 records of 128 instantaneous samples (15 tau each).
x = telegraph_traces(f_occ, tau, 1.2e-4, 400 * 128, 4, rng).sum(axis=1)
S2 = np.mean([psd_single_sided(s, 1.2e-4)[1]
              for s in x.reshape(400, -1).astype(float)], axis=0)[1:-1]
f2 = np.fft.rfftfreq(128, 1.2e-4)[1:-1]
for n_rec in (None, 128):
    fit = fit_telegraph_psd(f2, S2, fit_floor=False, n_avg=400, dt=1.2e-4,
                            n_record=n_rec)
    print(f"short records, n_record={n_rec!s:4}: tau = "
          f"{fit.tau_s * 1e3:.3f} +- {fit.sigma['tau_s'] * 1e3:.3f} ms")
```

```
instant, n_record=None: tau = 1.514 +- 0.032 ms, chi2 = 2228 for 509 dof
average, n_record=None: tau = 0.967 +- 0.017 ms, chi2 = 507 for 509 dof
average, n_record=1024: tau = 0.974 +- 0.017 ms, chi2 = 507 for 509 dof
Allan variance at 0.25 ms: measured 0.2368, averaging readout 0.2331, instantaneous samples 0.3716
Allan variance at 1.00 ms: measured 0.5668, averaging readout 0.5648, instantaneous samples 0.5968
short records, n_record=None: tau = 0.914 +- 0.019 ms
short records, n_record=128 : tau = 0.971 +- 0.022 ms
```

Example 15 assumes that each sample is the value of the signal at one
instant. Many readouts instead record the mean of the signal over each
sample interval (an integrating digitizer, or a boxcar average of a
faster record). The spectrum of such samples is the Lorentzian times
`sinc^2(pi f dt)`, folded back from above the Nyquist frequency, and
`sampling="average"` (new in 0.17.0) fits it in closed form. The
instantaneous model on the same data puts `tau` 51 % too long, with
chi2 more than four times the degrees of freedom. For the Allan
variance the averaging readout is simpler: the mean of `m` averaged
samples is the mean of the signal over `m dt`, so the continuous-time
closed form is exact (`avar_exponential(..., sampling="average")`
returns it). The 64-fold average of the simulation is close to a true
average over the interval (its spectrum differs by less than 0.05 %).

A periodogram of a record of `N` samples is, on average, the spectrum
smeared by the record (leakage). With `n_record=N` (new in 0.17.0) the
fit uses the exact expected periodogram of such a record. For the
short records of the last two lines (128 samples, 15 `tau`) the
Lorentzian of an infinite record puts `tau` 4.5 error bars low; with
`n_record` the difference is 1.3 error bars. Leakage matters even for
long records once many periodograms are averaged: in the tests, at 32
averages of 1024 samples (256 `tau`), `tau` comes out low by 0.2
(instantaneous samples) to 0.4 (averaged samples) error bars on
average without `n_record`, and without a bias with it.

## 17. A spectrum averaged into log-spaced bins

```python
import numpy as np
from absnoise import (telegraph_traces, psd_single_sided, fit_telegraph_psd,
                      telegraph_psd_model)

# 16 channels, f = 0.3, tau = 0.2 ms, 5 us steps, 8 segments of 4096
# samples (illustrative). Each periodogram bin is an average of 8.
rng = np.random.default_rng(6)
f_occ, tau, dt = 0.3, 2e-4, 5e-6
x = telegraph_traces(f_occ, tau, dt, 8 * 4096, 16, rng).sum(axis=1)
S = np.mean([psd_single_sided(s, dt)[1]
             for s in x.reshape(8, -1).astype(float)], axis=0)[1:-1]
fr = np.fft.rfftfreq(4096, dt)[1:-1]

# Log-spaced bins up to 25 kHz: each point averages `count` neighboring
# bins, so it rests on 8 * count periodogram values.
edges = np.geomspace(fr[0], 25e3, 31)
fb, Sb, nb = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (fr >= lo) & (fr < hi)
    if m.any():
        fb.append(fr[m].mean())
        Sb.append(S[m].mean())
        nb.append(8 * m.sum())
fb, Sb, nb = map(np.array, (fb, Sb, nb))
print(f"{fb.size} points, resting on {nb.min()} to {nb.max()} values")

S0_true = 4 * 16 * f_occ * (1 - f_occ) * tau
for label, n in (("one n_avg = 8", 8), ("n_avg per point", nb)):
    fit = fit_telegraph_psd(fb, Sb, fit_floor=False, n_avg=n, dt=dt)
    print(f"{label:15}: S0 = {fit.S0 / S0_true:.3f} +- {fit.sigma['S0'] / S0_true:.3f} x true, "
          f"tau = {fit.tau_s * 1e6:.1f} +- {fit.sigma['tau_s'] * 1e6:.1f} us, "
          f"chi2 = {fit.chi2:.1f} for {fit.chi2_dof} dof")
```

```
27 points, resting on 8 to 776 values
one n_avg = 8  : S0 = 0.936 +- 0.120 x true, tau = 184.2 +- 16.6 us, chi2 = 7.3 for 25 dof
n_avg per point: S0 = 0.932 +- 0.095 x true, tau = 190.5 +- 10.1 us, chi2 = 21.1 for 25 dof
```

Averaging neighboring frequencies into wider bins, as in Example 5,
reduces the scatter, but by a different amount for each point: here
the lowest point rests on the 8 periodograms alone and the highest on
776 values. Since 0.17.0 `n_avg` can be an array with one number per
point, and each point then gets its own offset and weight. With one
number for all points the fit takes the high-frequency points as far
noisier than they are: chi2 comes out at a third of the degrees of
freedom and the error bar of `tau` 64 % larger than with the array.
With the array, chi2 matches the degrees of freedom. The model is
evaluated at the mean frequency of each bin, so the bins should stay
narrow compared with the knee (here 0.09 decade each, knee at
800 Hz).

## 18. A readout with different noise in the two states

```python
import numpy as np
from absnoise import telegraph_traces, fit_hmm, markov_dwell_test

# A readout whose noise is larger when the level is filled: widths 0.2
# (empty) and 0.45 (filled), f = 0.3, tau = 1 ms, 50 us samples
# (illustrative values).
rng = np.random.default_rng(3)
dt = 5e-5
n = telegraph_traces(0.3, 1e-3, dt, 20000, 1, rng)[:, 0]
y = n + np.where(n == 1, 0.45, 0.2) * rng.standard_normal(n.size)

for equal in (True, False):
    model, _ = fit_hmm(y, equal_noise=equal)
    f_hat, tau_hat = model.rates(dt)
    err = model.uncertainties(y, dt)["sigma"]
    print(f"equal_noise={equal!s:5}: f = {f_hat:.3f} +- {err['f']:.3f}, "
          f"tau = {tau_hat * 1e3:.3f} +- {err['tauA'] * 1e3:.3f} ms, "
          f"widths {np.round(model.sigmas, 3)}, "
          f"decoded {(model.viterbi(y) == n).mean() * 100:.2f} %")

res = markov_dwell_test(y, model, n_boot=500, seed=0)
print(f"two widths: p = {res['p_value']:.2f} (dispersion), "
      f"successive stays: correlation {res['correlation']:+.3f}, "
      f"p = {res['p_correlation']:.2f}")

# Linked stays: every empty stay and the filled stay after it come from
# the same random number, so each state alone has geometric stays.
parts = []
while sum(len(p) for p in parts) < 20000:
    u = rng.random()
    k0 = int(np.ceil(np.log1p(-u) / np.log1p(-1 / 47)))
    k1 = int(np.ceil(np.log1p(-u) / np.log1p(-1 / 20)))
    parts += [np.zeros(k0, int), np.ones(k1, int)]
n2 = np.concatenate(parts)[:20000]
y2 = n2 + rng.normal(0.0, 0.3, n2.size)
model2, _ = fit_hmm(y2)
res2 = markov_dwell_test(y2, model2, n_boot=500, seed=0)
print(f"linked stays: p = {res2['p_value']:.2f} (dispersion), "
      f"successive stays: correlation {res2['correlation']:+.3f}, "
      f"p = {res2['p_correlation']:.3f}")
```

```
equal_noise=True : f = 0.261 +- 0.014, tau = 0.514 +- 0.026 ms, widths [0.275 0.275], decoded 98.34 %
equal_noise=False: f = 0.279 +- 0.019, tau = 0.898 +- 0.050 ms, widths [0.199 0.452], decoded 99.66 %
two widths: p = 0.43 (dispersion), successive stays: correlation -0.014, p = 0.70
linked stays: p = 0.29 (dispersion), successive stays: correlation +0.503, p = 0.004
```

In a dispersive readout the noise is often not the same for both
levels. `fit_hmm(..., equal_noise=False)` (new in 0.17.0) fits one
width per state. With one width for both, the decoder takes the large
noise of the filled level for extra flips: here `tau` comes out at
about half its value. With two widths the fit returns `f = 0.279` and
`tau = 0.898 ms`; the simulated path itself has `f = 0.279` and,
counted from its flips, `tau = 0.905 ms`. `uncertainties` gives error
bars for all six parameters (`sigma0`, `sigma1` in place of `sigma`).

`markov_dwell_test` also returns, since 0.17.0, the correlation of each
complete stay with the next one (each stay ranked among the stays of
its own state) and its p-value from the same simulated traces. In a
Markov process the stays are independent. The last trace has exactly
geometric stays in each state, so the dispersion test finds nothing
(p = 0.29), but every empty stay and the filled stay after it are
drawn from the same random number. The correlation test finds that
(0.503, p = 0.004). `p_value` is still the dispersion test alone, as
in earlier releases.

## 19. The best set of temperatures

```python
import numpy as np
from absnoise import design_ic_temperatures

# The planning case of Example 4: 15 reachable temperatures, pick 5.
Ic0, Tc, tau, sig = 2.0e-6, 0.75, 0.78, 0.02e-6
cand = np.linspace(0.03, 0.70, 15)
res = {}
for method in ("greedy", "exhaustive"):
    res[method] = design_ic_temperatures(cand, 5, sig, Ic0, Tc, tau,
                                         method=method)
    s = res[method]["sigma"]
    print(f"{method:10}: {np.round(np.sort(cand[res[method]['indices']]), 3)} K, "
          f"sigma(Tc) = {s['Tc'] * 1e3:.2f} mK, sigma(tau) = {s['tau']:.4f}")
gain = np.exp(res["exhaustive"]["log_det"] - res["greedy"]["log_det"]) - 1
print(f"determinant of the information: {gain * 100:.2f} % larger for the best subset")
```

```
greedy    : [0.03  0.078 0.365 0.413 0.7  ] K, sigma(Tc) = 4.84 mK, sigma(tau) = 0.0322
exhaustive: [0.03  0.078 0.413 0.461 0.7  ] K, sigma(Tc) = 4.94 mK, sigma(tau) = 0.0323
determinant of the information: 0.50 % larger for the best subset
```

`design_ic_temperatures(..., method="exhaustive")` (new in 0.17.0)
checks all 3003 subsets of 5 temperatures and returns the one with the
largest determinant of the information matrix, the quantity the greedy
method also increases step by step. Here the best subset beats the
greedy one by 0.5 % in the determinant, while its error bars for `Tc`
and `tau` are slightly larger: the determinant measures the volume of
the error ellipsoid of all three parameters, not each error bar.
`log_det` (new in 0.17.0) is returned by both methods. The exhaustive
search is refused above 2 000 000 subsets.

## 20. Error bars that include the heater calibration and the Monte Carlo

```python
import numpy as np
from absnoise import (RECIPES, SensorBudget, ep_temperature, fit_ep_coupling,
                      matched_recipe, click_monte_carlo, H_PLANCK)

# The heating curve of Example 12, with a heater calibration known to 5 %.
r = RECIPES[1]
P = np.concatenate([[0.0, 0.0], np.geomspace(1e-17, 3e-14, 12)])
rng = np.random.default_rng(5)
Te = ep_temperature(P, 0.03, r.area, 2.5, 3.0) + rng.normal(0.0, 1e-3, P.size)
for pse in (0.0, 0.05):
    fit = fit_ep_coupling(P, Te, r.area, Tp_K=0.03, sigma_Te=1e-3,
                          fit_Tp=True, power_scale_error=pse)
    G = fit.propagate(lambda s, d: SensorBudget(r, sigma=s, delta=d).Gep(0.225))
    print(f"heater known to {pse * 100:.0f} %: Sigma = {fit.Sigma:.2f} +- "
          f"{fit.sigma['Sigma']:.2f}, delta = {fit.delta:.3f} +- "
          f"{fit.sigma['delta']:.3f}, G_ep(0.225 K) = {G['value'] * 1e15:.1f} "
          f"+- {G['sigma'] * 1e15:.1f} fW/K")

# The click Monte Carlo of Example 7, now with its statistical errors.
b = SensorBudget(matched_recipe(0.05, W=5.3e-6, L=0.5e-6))
mc = click_monte_carlo(b, H_PLANCK * 26e9, tauA=1e-7, T0=0.05,
                       n_trials=200, seed=3)
print(f"SNR {mc['snr']:.2f} +- {mc['snr_err']:.2f}, efficiency "
      f"{mc['efficiency']:.3f} +- {mc['efficiency_err']:.3f}, dark fraction "
      f"{mc['dark_fraction']:.3f} +- {mc['dark_fraction_err']:.3f}")
```

```
heater known to 0 %: Sigma = 2.50 +- 0.06, delta = 3.002 +- 0.015, G_ep(0.225 K) = 136.2 +- 1.0 fW/K
heater known to 5 %: Sigma = 2.50 +- 0.14, delta = 3.002 +- 0.015, G_ep(0.225 K) = 136.2 +- 6.9 fW/K
SNR 1.86 +- 0.12, efficiency 0.820 +- 0.027, dark fraction 0.210 +- 0.029
```

The cooling law depends on `P / Sigma` only, so if the heater delivers
`k` times the power you think, the fit returns `Sigma / k` and the same
`delta` and bath temperature. `power_scale_error` (new in 0.17.0) adds
that uncertainty to `Sigma` (and so to everything `propagate` computes
from it, here `G_ep`); `delta` does not change. The click Monte Carlo
now reports the statistical errors of its results: the binomial error
of the two fractions and the first-order error of the SNR. The tests
compare all of them with the scatter over independent seeds.

## 21. Three stability measures, with error bars

```python
import numpy as np
from scipy import signal
from absnoise import (allan_variance, hadamard_variance, modified_allan_variance,
                      stability_edf, stability_interval)

# A simulated occupation trace: exponentially correlated noise (tau = 5
# samples, variance 1) on a slow linear drift, 4096 samples.
rng = np.random.default_rng(7)
phi = np.exp(-1 / 5.0)
e = rng.normal(size=4096) * np.sqrt(1 - phi ** 2)
e[0] = rng.normal()
y = signal.lfilter([1.0], [1.0, -phi], e) + 2e-4 * np.arange(4096)

m = [1, 8, 64, 512]
for name, fn, kind in (("Allan   ", allan_variance, "allan"),
                       ("modified", modified_allan_variance, "modified"),
                       ("Hadamard", hadamard_variance, "hadamard")):
    tau, v = fn(y, 1.0, m)
    edf = stability_edf(kind, y.size, m, lambda l: np.exp(-l / 5.0))["edf"]
    lo, hi = stability_interval(v, edf, 0.9)
    print(name + ": " + "; ".join(
        f"m={k}: {vk:.3g} [{a:.3g}, {b:.3g}] edf {d:.0f}"
        for k, vk, a, b, d in zip(m, v, lo, hi, edf)))
```

```
Allan   : m=1: 0.177 [0.17, 0.184] edf 3901; m=8: 0.402 [0.364, 0.446] edf 522; m=64: 0.138 [0.108, 0.183] edf 79; m=512: 0.0218 [0.0118, 0.057] edf 10
modified: m=1: 0.177 [0.17, 0.184] edf 3901; m=8: 0.281 [0.253, 0.316] edf 437; m=64: 0.0809 [0.0613, 0.113] edf 59; m=512: 0.012 [0.00555, 0.0476] edf 5
Hadamard: m=1: 0.128 [0.123, 0.134] edf 2702; m=8: 0.323 [0.291, 0.361] edf 468; m=64: 0.128 [0.098, 0.174] edf 66; m=512: 0.00773 [0.00387, 0.0245] edf 7
```

New in 0.18.0. The modified Allan variance and the Hadamard variance
join `allan_variance`. The Hadamard variance does not see the slow
drift: at m = 512 the Allan variance (0.0218) carries the drift's
`(c m)^2 / 2 = 0.0052` on top of the noise, the Hadamard variance does
not. Each estimate gets a confidence interval from `stability_edf`,
which computes the exact mean and spread of the estimator for the
noise model you give (here the exponential correlation of the trace,
without the drift) and turns them into equivalent degrees of freedom:
thousands at one sample, a handful at m = 512, where the interval
spans a factor of five. The intervals rest on that noise model; with a
drift that the model leaves out, read the Allan interval at long
averaging times as the noise part only.

