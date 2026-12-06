# How the results are checked

357 automated tests run on every push and pull request, on Python 3.9,
3.10, 3.11, 3.12, 3.13 and 3.14, and once more on Python 3.9 with the
oldest NumPy (1.24.0) and SciPy (1.10.0) the package allows. The
numerical checks compare the package with an exact formula, a second
calculation done a different way, or a simulation. A few checks
compare with stored numbers on purpose, for example the recipe table
(locked to its source) and one tabulated value of the BCS gap. Others
check that refusals fire. Since 0.16.0 every comparison with a
tolerance states its absolute tolerance, which is 0 wherever a
relative tolerance is quoted below. The main checks:

**Levels and gap**

- Short-junction limit: the exact solver gives
  `Delta sqrt(1 - tau sin^2(phi/2))` to 1e-12 (relative to `Delta`),
  for 6 transparencies and 4 phases.
- Fully transparent, finite length: the levels satisfy the known
  exact level condition for that case (the Kulik condition) to
  1e-10 rad.
- One clean channel at 1 mK: `Ic = 2 e Delta / hbar` within 0.5 %.
- BCS gap: equals `Delta0` at 0.01 `Tc` to 1e-10, is below 0.05
  `Delta0` at 0.99999 `Tc`, equals the tabulated 0.956887 at `Tc/2`
  within 2e-4, and falls monotonically.
- BCS gap near `Tc` (0.12.0): between 0.99 and 0.9998 `Tc` it equals
  direct solutions of the gap equation in integral form to 1e-9, and
  closer to `Tc` direct solutions of its Matsubara-sum form; the two
  forms agree to 1e-9 from 0.1 to 0.999 `Tc`. At 0.99999 and 0.999999
  `Tc` it matches the Ginzburg-Landau limit
  `u = (pi t / A) sqrt(8 ln(t1/t) / (7 zeta(3)))`, derived from the
  sum, to 2e-5. It is continuous at 0.99 `Tc` (1e-6), and below it
  returns the values of 0.11.0 (two checked to 1e-12).
- The free energy of the continuum (0.12.0): `F_bound + F_cont` stays
  continuous (within 2 % of the bound-level jump) where a bound level
  leaves for the continuum, and `continuum_free_energy` agrees with the
  `JunctionModel` code path to 5e-4.
- Short junction: the continuum carries no phase dependence (below
  1e-14).
- Levels at zero phase (0.13.0): the degenerate pair is returned twice,
  equal to the levels at `phi = 1e-6` within 1e-6; near zero phase
  (1e-9 to 1e-5) the levels satisfy the level condition with the angle
  `2 asin(sqrt(tau) sin(phi/2))` computed in the test to 1e-12 of that
  angle, and their splitting equals the first-order closed form within
  1e-5; `FiniteLJunction` gives the same `C_A` at `phi = 0` and
  `1e-7` (1e-9); away from the degeneracy the levels are identical to
  those of 0.12.1. For `tau = 1` the level near zero energy close to
  `phi = pi` is found (first-order closed form, 1e-6).
- Matsubara-sum current (0.13.0): for zero length it equals the
  closed-form short-junction current at every phase to 1e-9 of its
  maximum, at 0.027, 0.3 and 0.9 `Tc`, and its slope and cubic term
  equal their closed forms (derived in the test) to 1e-9 and 1e-8. At
  finite length (Ti/Al(thick)) it agrees with the level-plus-continuum
  `current_phase`, an independent calculation, within 2e-3 of the
  maximum away from zero phase, and its slope with an odd polynomial
  fitted to that current within 3e-3. The Legendre chi function used
  for the tail equals its series (1e-13) and `pi^2/8` at 1.
  `junction_properties` returns the closed-form slope and cubic term
  (1e-9, 1e-8; 0.12.1 was more than 1 % off in the cubic term), and
  `dIdphi0` the closed-form slope (0.12.1: 44 % low).
- Free energy speed-up (0.13.0): `free_energy_multi` and
  `free_energy_components` equal the 0.12.1 phase-by-phase loop (kept
  in the tests) to 1e-13 relative.
- Finite-length sums near zero phase (0.14.0): for `|phi|` below the
  difference step of 1e-3 rad, the inductance-readout responsivity and
  saturation ratio and the current-readout noise sum equal a
  calculation from the analytic level slopes and curvatures (implicit
  differentiation of the level condition along each branch, coded in
  the test) to 1e-6, and `C_A` to 1e-12. The 0.13.0 ratio was more
  than 10 times too large there. From `|phi| = 1e-3` on, the level data
  are identical to those of 0.13.0.
- Exact critical current (0.14.0): for zero length `Ic_matsubara`
  equals the closed-form maximum of the short-junction current at
  0.027 `Tc` to 1e-9 (its phase to 1e-6 rad), and the maximum over
  200 001 phases at 0.5 `Tc` to 1e-9. At finite length it agrees with
  the level-based `Ic` within 2e-3 and is never below the Matsubara
  current on a 40-phase grid. After `calibrate(method="matsubara")` it
  returns the measured `Ic20` (1e-12). In the `junction_properties`
  table with that method, the slope and the cubic term differ from the
  default only by the calibration scale (1e-12), and `Ic` is the
  `Ic_matsubara` value (1e-12).
- Matsubara sums at low temperature (0.17.0): the head-plus-integral
  sum equals the full sum of 0.16.0 (kept in the tests) for
  temperatures from 0.0027 to 0.3 `Tc`, lengths `c Delta` from 0 to 20
  and transparencies 0.05 to 1, to 3e-12 (measured 1.9e-12, the
  rounding of the full sum itself), and the current of MoRe at 20 mK,
  all 159 modes, to 1e-12 (measured 2.4e-14).

**Occupation noise and the bound**

- A uniform short junction reaches the Cauchy-Schwarz bound to 1e-9;
  a finite-length junction (Ti/Al(thick), two phases) never goes below
  it (to 1e-9).
- The occupation responsivity (how much the signal changes per
  kelvin) matches numerical differentiation to 1e-5, and `dIdphi0` matches its closed form to 1e-12.
- Master equation: without pair processes the variance is `2f(1-f)`
  and the correlation time `1/Gs`, both to 1e-12; the variance does not
  depend on the pair rate (1e-12); the correlation time never rises
  with the pair rate; probability is conserved (1e-14); the spectrum
  integrates to the variance within 5e-4.
- Telegraph Monte Carlo: the plateau within 10 %, half the plateau at
  the knee within 0.12, and the variance of 50-second averages equals
  `S(0)/(2t)` within 25 %.
- Exact sampling: the flip probabilities equal the matrix exponential
  of the two-state rate matrix (computed by SciPy) to 1e-9 relative,
  for occupations 0.02 to 0.9 and time steps from 1e-6 to 7 `tau`, and
  reduce to the first-order values for tiny steps (1e-5); traces
  sampled at `dt = tau` have autocorrelation `e^-k` at lags 1 to 3
  within 0.01 (the first-order rule would give 0).
- Periodogram: `sum(S) df` equals the variance of the data to 1e-12
  (Parseval), for even and odd lengths.
- Spectrum of a sampled trace (0.16.0): the closed form of
  `telegraph_psd_model(..., dt)` equals the transform of the sampled
  autocovariance, summed term by term, to 1e-9 for `dt/tau` from 0.01
  to 4, and the sum of the Lorentzian over its folded copies
  (`|n| <= 200 000`, the rest in closed form) to 1e-9. Its integral up
  to the Nyquist frequency is the variance (1e-10), and at
  `dt = 1e-4 tau` it equals the Lorentzian to 1e-6. Noise-free sampled
  spectra (from the autocovariance sum) give back `S0`, `tau` and the
  variance to 1e-6 and the floor to 1e-4. On 40 telegraph records
  sampled at `dt = tau/4`, the errors of `tau` and `S0` divided by
  their error bars have a mean within 0.6 of 0 and a spread between
  0.75 and 1.3, the mean `chi2/dof` is within 0.025 of 1, and the
  scatter of `tau` is within 20 % of the planned error bar; the
  Lorentzian fit with a floor is more than 2.5 % long on average. The
  planned error bars with `dt` equal the fit's within 0.1 %.
- `sigma_spectrum` (0.13.0): for `f` down to 1e-200 and at 0 and 1
  the variance, plateau and correlation time equal the closed form of
  two independent spins (1e-12; 0.12.1 stopped with an
  `AssertionError`); scaling all rates by 1e-20 to 1e15 rescales the
  result exactly (1e-12; 0.12.1 returned 0 below 1e-14); for ordinary
  inputs it equals the 0.12.1 code (kept in the tests) to 1e-12.
- Telegraph speed-up (0.13.0): the traces are identical to those of the
  0.12.1 step-by-step loop (kept in the tests) for eight sets of
  occupations, time steps and shapes, including block boundaries.
- `occupation_heat_capacities`: the bound part equals the level sum
  `C_A` of `FiniteLJunction` within 1e-5 (two code paths), also at
  phases off the old phase grid (0.16.0; 0.15.0 was 1.2 % off at
  `phi0 = 1.0`); the continuum part is exactly 0 at zero length; for
  Ti/Al/Au at 0.3 `Tc` it is positive and below 10 % of the total.
- `continuum_share` (0.16.0): at two grid phases it equals the 0.15.0
  computation (kept in the tests) to 1e-9, and across the midpoint
  between two grid phases it changes by less than 1e-5 (0.15.0 jumped
  by 0.007 in `share_I` there).
- Averaged samples (0.17.0): the spectrum of `sampling="average"`
  equals the Lorentzian times `sinc^2(pi f dt)` summed over 400 001
  aliases (1e-13; measured 1e-15) and the transform of the
  autocovariance of the averaged samples, obtained by numerical
  integration (1e-11; measured 5e-13); its integral up to the Nyquist
  frequency is the variance of the averaged samples (1e-10), and at
  `dt = 1e-4 tau` it is the Lorentzian (1e-6). Noise-free averaged
  spectra (from that autocovariance) give back `tau` and `S0` to 1e-9
  and the floor to 1e-7 (measured 8e-15 and 1.1e-14). On 40 records of
  exactly averaged telegraph noise (the time spent filled in each
  interval, from simulated switch times) at `dt = tau/4` the fit
  returns `tau` and `S0` with errors that, in units of their error
  bars, have mean -0.09 and 0.03 and spread 1.03 and 0.93, chi2/dof
  1.013, and a scatter of `tau` 2 % from the plan; the instantaneous
  model puts `tau` 57 % long there.
- Finite records (0.17.0): the expected periodogram of `n_record`
  equals the quadratic form `v^H C v` of the full covariance matrix of
  the samples, for both samplings and records of 16 to 257 samples
  (3e-12; measured 1.7e-13 for instantaneous samples, 1.8e-12 for
  averaged ones, where the quadratic form itself rounds), and the
  infinite-record spectrum for `2^20` samples (1e-4; measured 3e-5).
  The mean of 12 000 simulated periodograms of 128 samples follows it
  (largest deviation 2.3 standard errors over 63 bins) and not the
  infinite-record spectrum (8.5). On 30 such telegraph records the fit
  without `n_record` puts `tau` 2.9 error bars short on average; with
  it the mean is 0.06 (spread 0.76: the error bars are conservative
  there, because neighboring bins of a short record are correlated).
  On 300 spectra with exact Gamma scatter around the expected
  periodogram of 1024-sample segments, the fit without `n_record` is
  0.22 (instantaneous) and 0.40 (averaged) error bars low on average,
  and with it -0.007.

**Allan variance**

- Linear drift: the estimator gives `(c T)^2 / 2` to 1e-12.
- The closed form matches the defining integral, rewritten without
  cancellation and integrated adaptively, to 1e-9 from `T = 1e-8 tau`
  to `3 tau`, and its Taylor series `2r/3 - r^2/2 + 7r^3/30 - r^4/12`
  (`r = T/tau`) to 1e-12 at `r = 1e-3` (0.12.0).
- The closed form matches numerical integration of the defining
  integrals to 1e-6, and both limits to 1e-3.
- Telegraph Monte Carlo matches the closed form within 12 %, white
  noise matches `S0/(2T)` within 5 %.
- Sampled data (0.16.0): `avar_exponential(..., dt)` equals the
  defining double sum over the autocovariance, evaluated in 50-digit
  decimal arithmetic, to 1e-13 for windows of 1 to 60 samples and
  `dt/tau` from 1e-7 to 20. It equals `var (1 - e^(-dt/tau))` for one
  sample (1e-14) and `var/m` for samples far apart (1e-12), and the
  continuous form at 20 000 samples per window (1e-4). Telegraph noise
  sampled at `dt = tau/2` follows it within 3 %, while the continuous
  form lies 41 % (one sample) and 18 % (two samples) below it.
- Averaged samples (0.17.0): with `sampling="average"` the expected
  Allan variance equals the double sum over the autocovariance of the
  averaged samples in 50-digit arithmetic (1e-12; measured 3e-16) for
  windows of 1 to 60 samples and `dt/tau` from 1e-3 to 5; it is the
  continuous-time closed form.

**More stability measures and their error bars (new in 0.18.0)**
- `modified_allan_variance`, `hadamard_variance` and `allan_variance`
  against the independent `allantools` package (`mdev`, `ohdev`,
  `oadev` for frequency data) at m = 1, 3, 10 and 100 (1e-12).
- At m = 1 the modified variance is the Allan variance; a linear drift
  gives Hadamard variance 0 and Allan variance (c m)^2 / 2.
- `stability_edf` gives E[AVAR] = E[HVAR] = s2/m for white noise
  (1e-12); for exponentially correlated noise (tau = 5 samples, 512
  samples) its mean agrees with 2000 seeded series within 4 standard
  errors and its standard deviation within 6 %, for all three
  measures, and 90 % intervals cover the true value 87 % to 94 % of
  the time; for estimates that are exactly chi-squared,
  `stability_interval` covers at its level (within 1 %).

**Device budget**

- The frequency-noise spectrum is exactly half the plateau at the knee
  and 1/101 of it at ten times the knee (1e-12).
- The phonon resolution equals its closed form (1e-18 K); the
  occupation resolution respects the bound; the full energy resolution
  is never better than 0.99 times the occupation-only closed form.
- NEP: the phonon part equals `sqrt(4 kB T^2 G)` at every frequency to
  1e-14; the occupation part has exactly the shape
  `sqrt(1 + (2 pi f tau_th)^2)` (1e-12); the zero-frequency ratio of
  the two equals the documented criterion (1e-12) and doubles when
  `tauA` doubles (1e-12); the readout part rises faster.
- Energy resolution: the closed form equals adaptive numerical
  integration of `4 / NEP^2` over all frequencies to 1e-8 (two code
  paths), with and without a readout floor, for both readouts `"L"`
  and `"I"` and two correlation times; the bare closed form matches
  the same integration to 1e-9 for five sets of noise levels, and two
  exact limits (occupation noise only; readout floor only) to 1e-14.
  The 0.10.x band-limited integral (`method="grid"`) still equals the
  NEP integral on its own grid to 1e-10, and lies 3.3 % and 10.7 %
  above the closed form for `tauA` = 1 us and 1 ns.
- Out-of-range temperatures, correlation times and averaging times
  are refused, and (0.13.0) a negative readout floor in `nep_spectrum`.
- Readout bandwidth (0.14.0): the closed-form band integral equals
  adaptive quadrature to 1e-10 for real, complex, equal and nearly
  equal roots of the quartic, and without the quartic term. The
  band-limited resolution equals quadrature of `4 / NEP^2` from
  `nep_spectrum` to 1e-8, for both readouts with and without a floor,
  and falls as the bandwidth grows; at 1 Hz it equals
  `NEP(0) / sqrt(4 f_max)` (1e-12). The 0.10.x grid integral equals the
  closed form over its own band (1e-6). Without a floor the bandwidth
  for a factor `F` equals the closed form
  `sqrt(a / b) tan(pi / (2 F^2)) / (2 pi)` (1e-9); with a floor the
  resolution at the returned bandwidth is `F` times the unlimited value
  (1e-10).
- Log slopes (0.13.0): `ShortJunction.dlnIc_dT` at 0.99, 0.999 and
  0.9999 `Tc` equals a five-point derivative of `ic_model` (a separate
  implementation of Ic(T)) within 5e-3 (0.12.1: -inf above 0.998
  `Tc`); at 10 mK for MoRe both slopes are finite and below 1e-12
  (0.12.1: inf and NaN); at 0.5 `Tc` the value is the 0.12.1 one,
  bit for bit.
- `continuum_share` at 0.027 `Tc` returns a finite current share and
  NaN for the derivative share (0.12.1: `ZeroDivisionError`).

**Recipes and thermal model**

- The label, `Tc`, `tau`, `Ic20` and `Rn` of all six recipes equal
  Table I of Jung et al. exactly.
- Gate voltage 20 V gives the quoted density 1.7e16 m^-2 within 5 %;
  the heat capacity at 1 um^2, 1.7e16 m^-2 and 0.1 K lies between 4 and
  8 `kB`.
- `steady_temperature` round trip: `ep_power(steady_temperature(P))`
  returns `P` within `max(1e-12 P, 1e-30 W)`.
- Cooling-law fit (0.13.0): noise-free data return `Sigma`, `delta`
  (1e-8) and the bath temperature (1e-7); a Nelder-Mead search on a
  chi-square coded in the test finds the same minimum (1e-6); with
  `delta` and `Tp` fixed the error bar of `Sigma` equals the closed form
  `[sum (dTe/dSigma / sigma)^2]^(-1/2)` (1e-6); over 150 noisy fits the
  scatter of `Sigma` and `delta` is between 0.8 and 1.2 times the
  reported error bars and their means are within 4 standard errors of
  the true values; `G` equals `SensorBudget.Gep` with the fitted
  parameters (1e-14) and a numerical derivative of `ep_power` (1e-8);
  `propagate` is exact for a linear function (1e-10) and for `Sigma^2`
  (1e-9), and uses the marginal block when `Tp` is fitted; refusals
  and the near-linear warning fire.
- Heater calibration (0.17.0): fitting the powers times 1.3 gives
  `Sigma` times 1.3 and the same `delta` and bath temperature (1e-8;
  measured 3e-9, the optimizer's tolerance); `power_scale_error` adds
  exactly `(Sigma s)^2` to the variance of `Sigma`; over 150 heating
  curves with calibrations drawn from 1 +- 5 %, the scatter of `Sigma`
  is within 15 % of the stated error bar (measured 4 %) and 9 times
  the error bar without the calibration.

**Single photons**

- Matched design: `Delta(T0) / (kB T0) = 2.3994` to 1e-9, both from
  the gap equation and inside the `SensorBudget` of the matched recipe
  (0.10.x gave 2.39954 there).
- The starting electron temperature satisfies
  `gamma (T_pk^2 - T0^2) / 2 = E_gamma` to 1e-12 (this checks the
  starting point, not the time integration).
- The noiseless template dips and returns within 0.5 % of its start;
  the Monte Carlo has signal-to-noise above 1 and efficiency above the
  dark fraction.
- Two-temperature model: with nothing deposited, both temperatures
  stay exactly at the start value (not even rounding drift); with no
  escape, energy is conserved within 1e-5 and both temperatures end at
  the independently computed common temperature within 1e-5; with a
  very large phonon heat capacity it reproduces `click_template`
  within 1e-3; with escape on, both temperatures shed more than 99 %
  of their excursion.
- Click Monte Carlo errors (0.17.0): over 24 seeds of 60 records, the
  scatter of the efficiency, the dark fraction and the SNR equals the
  mean of their stated errors within 35 % (measured -0.2 %, -3.7 % and
  +7.9 %).

**Fits and decoder**

- Ic(T) model: the closed-form zero-temperature maximum equals a dense
  grid maximum within 1e-8 (transparencies 0.05, 0.3, 0.78, 0.99 and
  1); `ic_model`
  equals `ShortJunction.Ic` within 1e-12 for all six recipes; both are
  exactly 0 at and above `Tc`, and a planned point above `Tc` leaves
  the planned error bars unchanged (1e-12).
- Error propagation (`IcFit.propagate`): exact for a linear function
  of the parameters (1e-10, also the fit's own error bars and
  covariance block); for `Tc^2` the closed form `2 Tc sigma(Tc)`
  (1e-9) and the expected range of the nonlinearity measure; for the
  Josephson inductance, the spread of 400 parameter sets drawn from
  the covariance within 12 % (the standard error of that spread is
  3.5 %); refusals for a nonlinear function, `tau` within one error
  bar of 1, and non-finite results.
- Dwell-time check: stays counted by hand on a short path; the
  dispersion index of 200 000 geometric samples within 0.02 of 1; the
  simulated reference paths have the closed-form occupation and flip
  rate (1 % and 3 %); on 12 Markov traces (`telegraph_traces` plus
  noise, each fitted with `fit_hmm`) no p-value is below 0.01 and their
  mean lies between 0.3 and 0.75; a trace whose filled stays have two
  time scales gives dispersion above 1.4 and p-value at most 0.01.
- Ic(T) fit: noise-free data return `Ic0` and `Tc` within 1e-6 and
  `tau` within 1e-5; over 60 noisy fits the scatter is between 0.5
  and 1.5 times the reported error bars; a fitted recipe fed back into
  `ShortJunction` reproduces the curve within 1e-4.
- Spectrum fit: noise-free data return `S0` and `tau` within 1e-6 and
  the floor within 1e-4; on telegraph Monte Carlo, `tau` within 15 %,
  the variance within 15 % of the trace variance, `S0` within 20 %.
- Spectrum fit with `n_avg`: the offset correction changes `tau` by
  less than 1e-7 and scales `S0` and the floor by exactly
  `exp(ln n - psi(n))` (1e-7); on 300 spectra with the exact scatter
  of an average of two periodograms, the mean of `ln(S0_fit/S0)` is
  within 3 standard errors of 0 (0.10.x: -0.27), the floor within
  10 % (it keeps a bias of about -5 % from the fit's nonlinearity),
  the mean `chi2/dof` within 0.06 of 1 (0.10.x: 1.29), and the scatter
  of `tau` within 20 % of the planned error bar.
- Decoder: above 99.9 % of samples correct at noise 0.15; at noise 0.5
  the stated confidence matches the real accuracy within 0.01; the fit
  finds `f` and `tau` within 4 statistical errors and the levels and
  noise within 0.02; the log-likelihood never decreases (within 1e-6
  relative). `rates` inverts `from_rates` to 1e-9, also at
  `dt = 2 tau`.
- Decoder speed-up: the new recursions give the same posteriors,
  transition probabilities and log-likelihood as the 0.10.1 matrix
  code (kept in the tests) to 1e-12, and the same Viterbi path.
- Decoder error bars: the exact gradient equals finite differences of
  the log-likelihood to 1e-5; at high signal-to-noise the error bars
  of the flip probabilities equal the binomial closed form
  `sqrt(p (1 - p) / N)` within 0.5 %; over 30 simulated traces the
  errors of `tau` and `f`, divided by each trace's own error bar,
  have a standard deviation between 0.65 and 1.4 and a mean within
  0.6 of zero; at `dt = tau/2` the fit finds `tau` within 4 error bars
  (the 0.10.x conversion is more than 20 % off on the same fit).
- Decoder robustness: with one 200-sigma outlier (0.10.1 returned NaN)
  the log-likelihood equals a log-space forward recursion to 1e-10 and
  the fit runs with a non-decreasing likelihood; a single-sample trace
  matches its closed form to 1e-14.
- Decoder start: a noise-free trace filled 90 % of the time (which
  0.10.x could not start on) returns both levels to 1e-6 and the exact
  state sequence; the two-group split equals a brute-force search over
  all thresholds to 1e-12.
- Spectrum-fit covariance (0.14.0): over 400 spectra with the exact
  scatter of an average of four periodograms, the observed
  correlations of `S0`, `tau` and the floor agree with `cov` within
  0.12, and the observed scatter with its diagonal within 15 %;
  `sqrt(diag(cov))` equals `sigma` (1e-12).
- Dwell test speed-up (0.14.0): the batched decoder returns the same
  paths as `viterbi` (compared exactly, also with a far outlier and
  with exact ties), and `markov_dwell_test` the same p-values and
  dispersions as the 0.13.0 loop (kept in the tests).
- Files: Ic files round-trip exactly; trace files round-trip the
  samples exactly and `dt` within 1e-18 s.
- Tutorials (0.13.0, the third since 0.14.0): every script in
  `examples/` runs in the tests,
  and every printed line matches the output given in the README and
  in the script, each number within two units of its last printed
  digit.
- Spectrum fit with one `n_avg` per point (0.17.0): an array of equal
  values gives the scalar fit (1e-7; measured 2e-8, the optimizer's
  path) and the scalar plan (1e-12); on 300 spectra whose points rest
  on 1 to 40 periodogram values (exact Gamma scatter) the mean of
  `ln(S0_fit / S0)` is within 3 standard errors of 0 (measured 1.8),
  chi2/dof is 0.993 and the scatter of `tau` is 0.6 % from the plan;
  one mean number for all points puts `S0` 25 % low.
- Decoder with two noise widths (0.17.0): a pair of equal widths gives
  the one-width likelihood (1e-14), Viterbi path and posteriors; the
  exact gradient equals finite differences of the likelihood (1e-5;
  measured 3e-9); the batched decoder returns the `viterbi` paths
  exactly; over 16 traces with widths 0.2 and 0.45 the errors of
  `tau`, `f` and the two widths in units of their error bars have
  means between -0.16 and 0.39 and spreads between 0.65 and 1.05 (over
  60 other traces, `tau`: mean -0.03, spread 1.03), while the one-width
  model puts `tau` 37 % short.
- Correlation of successive stays (0.17.0): the statistic equals a
  hand count on a short path (1e-12); on a trace whose stays are
  exactly geometric in each state but linked from one stay to the next,
  the dispersion test gives p = 1.0 and the correlation test 0.00995
  (its smallest possible value with 200 simulated traces); on 10
  Markov traces the correlation p-values have mean 0.55 and are all
  above 0.05.

**Planning**

- Planned Ic(T) error bars equal the fit's within 5 %; 250 simulated
  cooldowns scatter in `Tc` within 20 % of the plan; a run below 0.3
  `Tc` is flagged and its `Tc` error is more than 10 times larger; the
  greedy design is never worse than 20 random choices.
- Planned spectrum-fit error bars equal the fit's within 0.1 %, also
  for non-integer `n_avg` (1.5, 2.5, 7.3; 0.12.0); the
  `sqrt(psi'(n_avg))` scaling holds to 1e-9; `averages_for_tau` returns the
  smallest sufficient number; 300 simulated spectra scatter in `tau`
  within 20 % of the plan; a band from `psd_band_for_tau` is accepted
  by the fit and returns `tau` within 1e-4.
- Exhaustive design (0.17.0): the returned subset equals a brute-force
  loop over all 330 subsets of 4 among 11 temperatures, its `log_det`
  that loop's largest value (1e-12), never below the greedy one.

## Corrections in earlier versions

**0.17.0 (this release) corrects inputs that gave silent nonsense or
a confusing error in 0.16.0.** Each was found by a test that fails on
0.16.0 and passes now (`tests/test_v017.py`). None of them changes the
output of Examples 1 to 15 or of the tutorials, and results for valid
inputs are unchanged.

- **A window that is not a whole number of samples.**
  `allan_variance(x, dt, m_list=[2.5])` used `m = 2` and reported it at
  `2 dt`, without notice (NumPy cut the value to an integer). It is
  refused now.
- **Parameters out of range that returned NaN.** `ic_model` with
  `tau = 1.2`, `tau = 0` or a negative temperature, `gap_bcs` with a
  negative temperature and `steady_temperature` with a negative bath
  temperature returned NaN (with a `RuntimeWarning` at most).
  `noneq_penalty(0.0, 0.3)` returned 4.6e149 (a division by its floor
  of 1e-300) and `noneq_penalty(0.2, 1.3)` returned 0.
  `tau_activated` at `T = 0` raised `ZeroDivisionError`,
  `channel_generator` built a rate matrix with negative rates from a
  negative rate, and `avar_white` returned NaN for a NaN input. All are
  refused now.
- **Decoder parameters.** `TelegraphHMM(..., sigma=nan)` was accepted,
  and every later call failed with "the trace contains non-finite
  samples", which pointed at the data instead of the model. A NaN
  noise width or level is refused when the model is built.
- **Time grids of the click functions.** `click_template` with a
  negative `dt` skipped its first stage without notice (it returned
  361 points from the second stage only, in the test case), and
  `dt = 0` raised `ZeroDivisionError`; `two_temperature_click` raised
  `ZeroDivisionError` for `dt = 0` and "negative dimensions are not
  allowed" for a negative `dt`; `click_monte_carlo` with one trial
  returned `snr = inf`. All are refused with a plain message.
- **Other inputs.** `matched_Tc(0.05, ratio=20)` stopped with SciPy's
  "f(a) and f(b) must have different signs"; it now names the range of
  ratios its search can reach (0.3068 to 10.58 at 50 mK).
  `telegraph_traces` cut 2.7 steps to 2. `save_trace_csv` wrote `nan`
  and `save_ic_csv` wrote decreasing temperatures, files that their
  own loaders refuse. `SensorBudget.freq_noise_spectrum` raised
  `TypeError` for a list of frequencies (it multiplied the list by a
  float); it now takes a list and refuses negative or non-finite
  frequencies, as `nep_spectrum` does.

**0.16.0 corrects five problems of 0.15.0.** Each was
found by a test that fails on 0.15.0 and passes now
(`tests/test_v016.py`). None of them changes the output of Examples 1
to 14 or of the tutorials.

- **Heat capacities and shares at a phase off the grid.**
  `occupation_heat_capacities(recipe, T, phi0)` and
  `continuum_share(recipe, T, phi0=...)` computed the free energy on a
  grid of `n_phi` phases (default 81, spacing 0.039 rad) and returned
  the value at the grid phase nearest to `phi0`, up to 0.020 rad away.
  For Ti/Al/Au at 0.3 `Tc` and `phi0 = 1.0`, `C_bound` was
  1.28775e-21 J/K (its value at 0.982 rad) instead of 1.30354e-21
  J/K, 1.2 % off the level sum `C_A` of `FiniteLJunction` at the same
  phase; `share_CA` was 0.026745 instead of 0.026097. For Ti/Al/Au
  narrowed to 0.3 um at 0.225 K and `phi0 = 1.0`, `continuum_share`
  gave `share_I` -0.25436 instead of -0.25109 and `share_dIdT`
  -0.10794 instead of -0.10481. Both now evaluate at `phi0` itself
  (`continuum_share` with the same difference step as before). At a
  grid phase, including the default `pi/2`, the results are unchanged.
- **`nan` and `inf` in data files.** Python reads them as numbers, and
  the loaders passed them on. A `nan` temperature passed the "strictly
  increasing" check (every comparison with `nan` is false), and a
  `nan` time made `load_trace_csv` return `dt = nan`. Both loaders now
  refuse the file and name the line.
- **Unknown readout in `ShortJunction`.** `andreev_sums` took any
  `which` other than `"I"` as `"L"`: `which="i"` returned the
  inductance-readout responsivity (-2.788e-7 instead of -3.311e-7 for
  the current readout of Ti/Al/Au at `phi = 1` and 0.225 K).
  `temperature_bound` used the opposite rule for the phase. A
  temperature at or above `Tc` raised `ZeroDivisionError`, a negative
  one returned NaN, and a negative `tauA` NaN. All are refused now
  (`SensorBudget` already refused them).
- **`two_temperature_click` without checks on `tauA` and `T0`.** With
  `tauA = -1e-7` it ran and returned an occupation that left its
  equilibrium (1.0012 after 2 ns in the test case, above its largest
  possible value 1); a NaN deposit or phonon parameter gave NaN
  trajectories. It now checks its inputs as `click_template` does.
- **Sample intervals.** `psd_single_sided(x, -1.0)` returned a
  negative spectrum at negative frequencies, `allan_variance` accepted
  an infinite or NaN `dt` (infinite or NaN averaging times), and
  `TelegraphHMM.rates(-1.0)` returned a negative correlation time
  (-32.83 for flip probabilities 0.01 and 0.02). All three refuse such
  a `dt` now.

**0.15.0 corrects the default calibration.** Up to
0.14.0, `JunctionModel.calibrate` and `junction_properties` set the
scale so that the level-based `Ic`, the largest value of
`current_phase` on its phase grid, equals the measured `Ic20`. For MoRe
that value lies 1.7 % above the exact maximum of the same model, so
the exact critical current of a calibrated MoRe model at 20 mK was
1.7 % below the measured value it was calibrated to (0.98344 `Ic20`).
Both now use the exact maximum (`Ic_matsubara`) by default, and the
exact critical current equals `Ic20` (1e-9 in the test). The scales
of the shipped recipes, before and after:

| Recipe | 0.14.0 (`method="levels"`) | 0.15.0 (default) | Change |
|---|---|---|---|
| Ta(10)/Ti(60)/Au(5) | 0.383553 | 0.382872 | -0.18 % |
| Ti(6)/Al(60)/Au(5) | 0.517814 | 0.517578 | -0.05 % |
| Ti(6)/Al(70) | 0.554064 | 0.553802 | -0.05 % |
| Ti(6)/Al(200) | 0.658375 | 0.658100 | -0.04 % |
| Ti(6)/Nb(5)/NbN(50) | 0.133312 | 0.133331 | +0.01 % |
| MoRe(50) | 0.492841 | 0.501142 | +1.68 % |

Every quantity of a calibrated `JunctionModel` scales with it. Of the
README examples only Example 11 changes, in the last digit of `L_J`
(0.2195 to 0.2196 nH and 0.2219 to 0.2220 nH). Pass
`method="levels"` to reproduce 0.14.0. The calibration of MoRe now
takes about 27 s instead of 4 s (the cost of the exact maximum grows
as `1/T`); for the other recipes it took 1 to 10 s either way.
`ShortJunction.calibrate` was always exact and is unchanged. Tests:
`tests/test_v015.py`.

**0.14.0 corrects one result of 0.13.0.** It was found
by a test that fails on 0.13.0 and passes now (`tests/test_v014.py`).
It does not change the output of Examples 1 to 12.

- **Finite-length sums near zero phase.** `FiniteLJunction` takes the
  slopes and curvatures of the levels by central differences with a
  step of 1e-3 rad, and matched the levels at the three phases by
  their order in energy. At `phi = 0` the two levels of an Andreev
  doublet cross. For `|phi|` below the step, the stencil therefore
  switched from one level to the other in the middle: the slope of a
  doublet level came out as `-alpha phi / dphi` instead of `-alpha`,
  and its curvature as about `-2 alpha / dphi` (`alpha` is the slope
  of the doublet splitting). For Ti/Al(thick) at 0.3 `Tc` and
  `phi = 1e-4`, `saturation_ratio(..., "L")` was 853.79 instead of
  1.00747 (the value just outside the step). Each level is now followed
  along its own branch there. `C_A` was not affected, and from
  `|phi| = 1e-3` on nothing changed.

Also: the module docstring of `absnoise.levels` said that the junction
current counts bound states only; the code has included the continuum
since 0.1.0, and the docstring now says so.

**0.13.0 corrects six results of 0.12.1.** Each was
found by a test that fails on 0.12.1 and passes now
(`tests/test_v013.py`). None of them changes the output of Examples 1
to 10.

- **The slope of the full model at zero phase.**
  `JunctionModel.dIdphi0` fitted a cubic to the first 8 points of
  `current_phase`. The first point is a one-sided difference, about 14
  times too large, and the next points scatter by up to 17 % because
  bound levels leave the gap there and the bound and continuum parts
  nearly cancel. For a junction of zero length, where the exact slope
  is known in closed form, the result was 44 % low; for Ti/Al/Au at
  0.3 `Tc` it was 1.229e-6 instead of 2.865e-6 A/rad (before the
  calibration scale). `junction_properties` used a two-term fit over
  0 to 0.76 rad (`cpr_coeffs`) instead: its slope was within 5e-4,
  but its cubic term `a3` was 2.3 % off for zero length and 6.1 % for
  Ti/Al/Au at 0.3 `Tc` (-1.0077e-7 instead of -9.495e-8 A/rad^3; slope
  1.484052e-6 instead of 1.483368e-6 A/rad). Both now come from the
  exact Matsubara sum (`cpr_series`). `cpr_coeffs` itself is unchanged.
- **Levels at zero phase.** At `phi = 0` the two levels of each
  Andreev pair coincide, and `abs_energies` returned them once. The
  same happened for every phase below about `2e-8 / sqrt(tau)`,
  because the angle `arccos(1 - tau + tau cos(phi))` was taken of a
  number already rounded to 1. `FiniteLJunction` at `phi = 0` then
  counted half of the occupation heat capacity (Ti/Al(thick) at 0.3
  `Tc`: 1.7417e-21 instead of 3.4835e-21 J/K). The angle now comes from
  `2 asin(sqrt(tau) sin(phi/2))` near zero phase (and from a matching
  form near `pi`, which also finds the level near zero energy of a
  transparent channel close to `phi = pi`), and equal levels are kept.
  Away from those points the levels are identical to 0.12.1.
- **Log slopes of the short junction.** `ShortJunction.dlnIc_dT` and
  `dlnI1_dT` used a fixed step of 2e-3 `Tc`. Below that temperature
  the lower point was negative (MoRe at 10 mK: inf and NaN instead of
  0); within 2e-3 `Tc` of `Tc` the upper point had no supercurrent
  (Ti/Al/Au at 0.999 `Tc`: -inf instead of -1320 1/K). The step is
  now at most `T/2` and `(Tc - T)/10`; between 0.004 and 0.98 `Tc` it
  is unchanged. Between 0.98 and 0.998 `Tc` the values change because
  the old step was too coarse there (at 0.997 `Tc`: -532.6 before,
  -443.6 now, against -442.1 from a fine derivative of `ic_model`; the
  new step leaves a difference error below 0.4 % up to `Tc`).
- **Master equation with tiny occupations or slow rates.**
  `sigma_spectrum` divided by the square root of the stationary
  probabilities, which underflows for `f` below about 1e-162, and
  stopped with an `AssertionError` there and at `f = 0` or 1. It also
  dropped every mode with a rate below 1e-14 in the chosen unit, so
  with `Gs = Gp = 1e-15` it returned `S0 = 0` and `tau_eff = 0`
  (instead of `0.75 / Gs`). It now builds the symmetrized rate matrix
  from its closed-form entries and removes only the stationary mode.
- **`continuum_share` at low temperature.** Below about 0.03 `Tc`
  `dI/dT` is below rounding, and the share of `dI/dT` was 0/0: 0.12.1
  stopped with `ZeroDivisionError` (Ti/Al/Au at 20 mK, for example).
  Below 0.002 `Tc` its temperature step reached negative temperatures.
  It now returns NaN for that share, and the step is limited as for
  the log slopes.
- **Negative readout floor in `nep_spectrum`.** It was accepted and
  gave a NaN readout channel and a total below the other channels;
  it is refused now, as in `energy_resolution`.

**0.12.0 corrects five results of 0.11.0.** Each was
found by a test that fails on 0.11.0 and passes now
(`tests/test_v012.py`). None of them changes the output of an example
in this README.

- **The gap just below `Tc`.** `gap_bcs` read the gap from a cubic
  spline in `T/Tc` that ended at 0.9995 `Tc` and returned 0 above it.
  The gap closes as a square root, which such a spline cannot follow.
  Between 0.9995 `Tc` and `Tc` the result was 0 instead of 0.039 to
  0.006 `Delta0` (at 0.9997 `Tc`: 0 instead of 0.0307 `Delta0`), and
  `SensorBudget` refused those temperatures as "at or above Tc".
  Below, the spline was off from the solution of its own gap equation
  by +0.13 % at 0.998 `Tc` (0.077956 instead of 0.077854 `Delta0`)
  and by -0.67 % at 0.999 `Tc` (0.054884 instead of 0.055252; see
  [Limits](limits.md#limits) for how this equation differs from exact BCS
  theory this close to `Tc`). From 0.99 `Tc` on, the gap now comes from a table of
  `u / sqrt(1 - t/t1)`, built from the Matsubara-sum form of the same
  gap equation. It agrees with direct solutions to better than 1e-9.
  Below 0.99 `Tc` nothing changed.
- **Allan variance for short averaging times.** The four terms of the
  closed form of `avar_exponential` cancel to order `(T/tau)^3`, so
  for `T` much shorter than `tau` the result was mostly rounding
  error. With `var = tau = 1`: at `T = 1e-4` 6.66578e-5 instead of
  6.66617e-5, at `T = 1e-5` 7.77e-6 instead of 6.67e-6 (17 % high),
  and at `T = 1e-6` -1.1e-4 (negative) instead of 6.67e-7. Below
  `T = tau/2` the bracket is now summed as its Taylor series; the
  tests compare it with the defining integral, rewritten so that it
  does not cancel, to 1e-9.
- **Critical current above `Tc`.** `ic_model` and `ShortJunction.Ic`
  returned NaN at and above `Tc` (0/0 with a closed gap); the
  supercurrent there is 0. Through NaN sensitivities,
  `plan_ic_measurement` then called any plan with one temperature
  above `Tc` "not identifiable" (identifiable False, no error bars).
  Now such a point adds no information, and the plan equals the plan
  without it.
- **Sign of the continuum free energy.** The function
  `absnoise.levels.continuum_free_energy` returned the opposite sign
  of the continuum free energy that `JunctionModel` (and so the
  current, `continuum_share` and `occupation_heat_capacities`)
  uses. Its docstring said the sign was fixed by continuity of the
  total free energy where a bound level leaves for the continuum. With
  the old sign the total jumped there by twice the free energy of the
  departing level (2.013 `Delta` instead of 0.007 `Delta` across
  0.06 rad, in the test case). `JunctionModel` was right and is
  unchanged.
- **Planned spectrum error bars for a non-integer `n_avg`.**
  `plan_psd_measurement` truncated `n_avg` to an integer, although
  the fit accepts an effective number of averages. For the band of
  Example 4 with `n_avg = 1.5`, it planned `sigma(tau)` = 159.0 us
  (the value for `n_avg = 1`) while the fit reports 119.9 us. It now
  uses `n_avg` as given.

**0.11.0 corrects five results of 0.10.1.** Each
change below alters numbers that earlier versions printed.

- **Energy resolution.** `SensorBudget.energy_resolution` integrated
  numerically between two cut-off frequencies. Above the upper cut-off
  the integrand still carries weight (it falls only as `1/f^2` while
  occupation noise dominates, and stays flat where phonon noise
  dominates), so the result was too large: by 3.3 % in Example 1
  (1.810e-22 J before, 1.752e-22 J now), by 10.7 % for Ti/Al/Au at
  0.3 `Tc` with `tauA` = 1 ns, and by 18 % with `which="I"` there.
  The integral now has a closed form. `method="grid"` gives the old
  numbers.
- **Correlation time from sampled traces.** `TelegraphHMM.rates`
  turned the per-sample flip probability `s = p_up + p_dn` into
  `tau = dt / s`, which is right only for samples much closer than
  `tau`. For a process running in continuous time and read every
  `dt`, the exact relation is `tau = -dt / ln(1 - s)`. The old value
  was too long by 2.5 % at `dt = 0.05 tau` and by 27 % at
  `dt = 0.5 tau`. `f` was not affected. The simulator
  `telegraph_traces` used the matching first-order flip
  probabilities, so the package agreed with itself but not with a
  real, continuously running process. It now samples the continuous
  process exactly, and any time step is allowed. Examples 5 and 6
  therefore print slightly different numbers (Example 6 printed
  `f = 0.297, tau = 0.977 ms` before).
- **Spectrum fit with `n_avg`.** The fit treated the logarithm of an
  averaged periodogram as unbiased with variance `1/n_avg`. Its mean
  is in fact low by `psi(n) - ln n` and its variance is `psi'(n)`, so
  `S0` and the floor were low by a factor 0.56 (n = 1), 0.76 (n = 2),
  0.88 (n = 4) or 0.992 (n = 64), and `chi2` high by 64 % (n = 1)
  or 0.8 % (n = 64). `tau` is unchanged. The planner now uses the
  same scatter: Example 4 prints 15.56 us and 1709 averages (15.50 us
  and 1708 before).
- **Matched design.** `matched_Tc` solved the gap equation with
  `Delta0 = 1.7639 kB Tc`, while `Recipe` (and so the budget of
  `matched_recipe`) uses 1.764. The budget then saw
  `Delta(T0)/(kB T0) = 2.39954` instead of the stated 2.3994;
  `matched_Tc(0.05)` moves from 0.0776088 K to 0.0776059 K.
- **Periodogram.** `psd_single_sided` doubled the Nyquist bin (the
  highest frequency, for an even number of samples), so the spectrum
  held slightly more than the variance of the data.

Also: `SensorBudget` methods refuse temperatures at or above `Tc`
(they raised `ZeroDivisionError`), zero or negative temperatures, and
non-positive `tauA` (a negative value gave NaN); and the decode module
docstring promised likelihood-based error bars that did not exist
until `uncertainties`.

**0.10.1 fixes four problems in 0.10.0.**

- **NumPy 1.x.** The package allows NumPy 1.24 and newer, but four
  integrals called `numpy.trapezoid`, which exists only from NumPy 2.0.
  On NumPy 1.x, `energy_resolution`, the current and free-energy
  methods of `JunctionModel` (`Ic`, `calibrate`, ...),
  `junction_properties`, `continuum_share` and
  `occupation_heat_capacities` stopped with an `AttributeError`. They
  now work on both, and NumPy 1.24.0 with SciPy 1.10.0 is tested.
- **Current readout in `energy_resolution`.** With `which="I"` it used
  the phase 1e-4 rad instead of the phase of maximum current that
  `freq_noise_spectrum`, `nep_spectrum` and
  `energy_resolution_analytic_A` use. Its result disagreed with the
  NEP-based value (it was 66 % larger without a readout floor in the
  example setup of the tests). The default `which="L"` was not affected.
- **Full transparency.** `ic_model` returned NaN at `tau = 1`, which
  the fit's bounds and the planner allow; `plan_ic_measurement` then
  reported such a junction as not identifiable. It now uses the
  correct limit, `Delta0/2`.
- **`n_avg` below 1.** `fit_telegraph_psd` accepted `n_avg = 0` or a
  negative value and returned infinite or NaN error bars. It now
  refuses, as the planner already did.

Also: `TelegraphHMM` and `fit_hmm` were importable from `absnoise` but
missing from `__all__`; they are now listed. Docstrings that described
tests that do not exist (a Monte Carlo check of the pair-process
model, a convergence-order check of the two-temperature integrator, a
continuity check of the continuum sign, a comparison of the telegraph
simulation with the occupation sums) now say what is and is not
tested, and the spectrum-fit notes now give the floor's real test
tolerance (1e-4, not 1e-6).

**What the 0.10.0 README overstated.** It said the checks run on
Python 3.9-3.14 (Python 3.10 was not in the CI matrix), gave "every
spectrum" a Monte-Carlo check (the master-equation spectrum has none),
called the Ic(T) covariance "exact" (it is the linearized estimate),
said the tests lock "every recipe number" (they lock `Tc`, `tau`,
`Ic20`, `Rn` and the label, not the geometry and gate voltage), said
no check uses a stored number (the recipe table and one gap value do),
described a machine-precision "energy conservation of the click
integrator" (the check covers the starting temperature only), and
said the file loaders flag unit mix-ups (that is `validate_ic_data`).

No earlier release records a correction. The full history is in
[CHANGELOG.md](../CHANGELOG.md).
