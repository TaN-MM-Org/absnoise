# Limits, and when it refuses

## When it refuses, and why

`absnoise` raises an error instead of guessing when:

- `two_temperature_click` is called without all three phonon parameters
  (`c_ph`, `kappa_pb`, `delta_pb`): they are measurements of a real
  device, and none are shipped. It also refuses a non-positive `c_ph`
  or `delta_pb`, a negative `kappa_pb` or a negative deposited energy.
- `fit_telegraph_psd` gets a spectrum that changes by less than a
  factor of 4 across the band, or whose fitted knee lies outside
  `[2 f_min, f_max/2]`: such a band cannot determine `tau`. It also
  needs at least 8 points, positive frequencies (drop the zero-frequency
  point), a positive PSD and, if given, `n_avg >= 1`.
- `plan_psd_measurement` and `averages_for_tau` get a planned band the
  fit would refuse (the same rules, applied in advance), `n_avg < 1`
  or not finite, or a non-positive target; `psd_band_for_tau` gets a margin below 4.
- `fit_ic_curve` gets fewer than 4 points, fewer than 5 points without
  measurement errors (the noise level must then be estimated from the
  residuals), non-finite values, non-positive temperatures or currents,
  or non-positive errors. It raises `RuntimeError` if the fit does not
  converge or the data cannot separate the three parameters. If the
  data stay below 0.3 `Tc`, it warns (it does not refuse) that `Tc`
  and `tau` are weakly determined.
- `plan_ic_measurement` and `design_ic_temperatures` get `tau` outside
  (0, 1], a non-positive `Ic0`, `Tc`, temperature or error, a number of
  picks outside 3 to the number of candidates, or candidates that
  cannot determine the parameters even all together.
- a data file has the wrong header or number of fields, fewer than 2
  rows, temperatures that do not strictly increase, or (for a trace) a
  time grid that is not uniform; the file is refused, not repaired.
  `validate_ic_data` refuses non-finite values, non-positive
  temperatures and negative currents.
- `allan_variance` gets fewer than 4 samples, non-finite samples, a
  `dt` that is not finite and positive (non-finite since 0.16.0) or a
  window outside `1 <= m <= len(x)//2`; the
  closed forms get a negative variance or PSD, or non-positive times
  (`avar_exponential` also refuses non-finite inputs).
  `modified_allan_variance` and `hadamard_variance` (since 0.18.0)
  refuse the same, with windows up to `len(x)//3`; `stability_edf`
  refuses an unknown kind, an autocovariance with fewer than `n` lags,
  non-finite values or a non-positive variance, and windows too long
  for `n`; `stability_interval` a level outside (0, 1).
- `TelegraphHMM` gets flip probabilities outside (0, 1), a non-positive
  noise or not exactly two levels.
- `steady_temperature` gets a negative power; `nep_spectrum` gets a
  negative or non-finite frequency; `click_template` and
  `two_temperature_click` get a scenario other than `"C"` or `"T"`.
- a `SensorBudget` method gets a temperature that is not positive, or
  one at or above `Tc` where the gap has closed (only `Ce`, `Gep`,
  `tau_th` and `dT_phonon` work above `Tc`), a non-positive `tauA` or
  averaging time, a `which` other than `"L"` or `"I"`, or a negative
  readout floor. (Up to 0.10.x these gave a `ZeroDivisionError` or a
  silent NaN.) `matched_Tc` gets a non-positive `T0`.
- `telegraph_traces` and `flip_probabilities` get `f` outside [0, 1]
  or a non-positive `tauA` or `dt`. (Up to 0.10.x `telegraph_traces`
  instead refused coarse time steps, with a Python `assert`.)
- `IcFit.propagate` finds that the result is too nonlinear over the
  error bars (second-order change over one standard deviation above
  `max_nonlinearity` times the error bar, default 0.1), that a
  parameter would leave its range within one standard deviation
  (`Ic0 > 0`, `Tc > 0`, `0 < tau <= 1`), or that `func` returns a
  non-finite value.
- `markov_dwell_test` gets fewer than `min_dwells` (default 30)
  complete stays in a state, a mean stay below 2 samples (sampling too
  coarse), fewer than 19 simulated traces, or a model that is not a
  `TelegraphHMM`.
- `click_template` gets a negative or non-finite deposited energy, or
  a non-positive `tauA` or `T0`.
- `fit_hmm` gets fewer than 4 samples, non-finite samples or a
  constant trace; `forward_backward` and `viterbi` get an empty trace; `rates` gets flip probabilities adding up to 1 or
  more (successive samples anti-correlated: no telegraph process does
  that); `uncertainties` finds that the likelihood is not at a
  maximum or does not determine all five parameters.
- `fit_ep_coupling` (0.13.0) gets arrays of different lengths,
  non-finite values, a negative power, a non-positive temperature,
  area or error, too few points (the number of fitted parameters plus
  1, or plus 2 without errors), no heated point, or no point above the
  bath. It refuses a fit whose exponent ends at the edge of its search
  range (1 to 8) and data that cannot separate the parameters, and it
  warns when every point stays within 10 % of the bath in `Te^delta`.
  `EPCouplingFit.propagate` refuses in the same cases as
  `IcFit.propagate`. `ep_temperature` refuses a negative power and
  non-positive parameters.
- `sigma_spectrum` (0.13.0) gets `f` outside [0, 1], a non-positive or
  non-finite `Gs`, or a negative `Gp`.
- `ShortJunction.dlnIc_dT` and `dlnI1_dT` (0.13.0) get a temperature
  that is not positive or is at or above `Tc`; `continuum_share` gets a
  temperature outside (0, `Tc`). `SensorBudget.nep_spectrum` refuses a
  negative or non-finite readout floor (0.13.0), as `energy_resolution`
  already did.
- `energy_resolution` and `matched_filter_sigma` (0.14.0) get an
  `f_max` that is not finite and positive, or an `f_max` with
  `method="grid"`; `bandwidth_for_resolution` gets a `factor` that is
  not finite or not above 1.
- `JunctionModel.Ic_matsubara` (0.14.0) gets a temperature that is not
  positive, a model without a gap, fewer than 5 grid phases or a phase
  tolerance outside (0, 0.1); `calibrate` and `junction_properties` get
  a `method` other than `"levels"` or `"matsubara"`.
- `FiniteLJunction.andreev_sums` and `saturation_ratio` (0.14.0) get a
  `which` other than `"I"` or `"L"` (it was taken as `"L"`) or a
  temperature that is not positive or is at or above `Tc` (a NaN ratio
  up to 0.13.0); `SensorBudget` gets a `sigma`, `delta`, `L_r` or
  `nu_r` that is not finite and positive.
- `fit_telegraph_psd`, `plan_psd_measurement` and `averages_for_tau`
  (0.16.0) get a `dt` that is not finite and positive, or, with `dt`, a
  frequency above the Nyquist frequency `1/(2 dt)`; `avar_exponential`
  gets a `dt` that is not finite and positive, or an averaging time
  that is not a whole number of samples.
- `load_ic_csv` and `load_trace_csv` (0.16.0) find `nan` or `inf` in
  the file. `ShortJunction.andreev_sums` and `temperature_bound` get a
  `which` other than `"I"` or `"L"`, a temperature that is not
  positive or is at or above `Tc`, or (`temperature_bound`) a `tauA` or
  `t_int` that is not finite and positive. `two_temperature_click` gets
  a non-finite input or a non-positive `tauA` or `T0`.
  `psd_single_sided` gets a `dt` that is not finite and positive, or
  non-finite samples; `allan_variance`, `TelegraphHMM.rates` and
  `uncertainties` get a `dt` that is not finite and positive. `continuum_share` gets a `phi0`
  closer than one grid step to 0 or `pi`, and
  `occupation_heat_capacities` a `phi0` outside (0, `pi`), a
  temperature outside (0, `Tc`) or a `dT_frac` outside (0, 1).
- the spectrum functions (0.17.0) get a `sampling` other than
  `"instant"` or `"average"`, `sampling="average"` or `n_record`
  without `dt`, an `n_record` that is not a whole number of at least 4,
  or, with `n_record`, a frequency that is not a bin `j / (n_record dt)`
  with `0 < j < n_record / 2`; `fit_telegraph_psd` and
  `plan_psd_measurement` get an array `n_avg` of the wrong length or
  with a value below 1.
- `TelegraphHMM` (0.17.0) gets a noise width or a level that is not
  finite, or more than two widths. `design_ic_temperatures` gets a
  `method` other than `"greedy"` or `"exhaustive"`, or more than
  2 000 000 subsets to check. `fit_ep_coupling` gets a negative or
  non-finite `power_scale_error`.
- (0.17.0) `allan_variance` gets a window that is not a whole number of
  samples; `avar_white` a non-finite input; `ic_model` a `tau` outside
  (0, 1], a `Tc` that is not finite and positive, or a negative
  temperature; `gap_bcs` a negative or non-finite temperature or a `Tc`
  that is not finite and positive; `steady_temperature` a negative bath
  temperature or a non-positive area, `sigma` or `delta`;
  `noneq_penalty` an `f` outside (0, 1) or a `q` outside [0, 1];
  `tau_activated` a `T` or `tau0` that is not finite and positive;
  `channel_generator` the inputs `sigma_spectrum` refuses; `matched_Tc`
  a `ratio` that no `Tc` between 1.01 and 6 times `T0` gives (the error
  names the range); `click_template` and `two_temperature_click` a time
  step that is not finite and positive or a negative end time;
  `click_monte_carlo` fewer than 2 trials; `telegraph_traces` a number
  of steps or channels that is not whole; `save_ic_csv` and
  `save_trace_csv` values that their loaders would refuse;
  `freq_noise_spectrum` a negative or non-finite frequency.

## Limits

- The error bars of `stability_edf` and `stability_interval` (since
  0.18.0) rest on the noise model you give: a stationary Gaussian
  process with that autocovariance. Drift, steps, flicker and random-walk
  noise are not stationary and are not covered; a telegraph signal is
  not Gaussian, so its spread is approximate (the tests use Gaussian
  noise with the telegraph's exponential correlation). The mean and the
  spread are exact under the model; the interval matches them to a
  chi-squared distribution (Satterthwaite), which in the tests covered
  87 % to 94 % at a 90 % level, a little wide at a few degrees of
  freedom. The cost grows with the number of samples times the window
  length.
- Total, time and Theo variances and the automatic identification of
  noise types are not included.

- The correlation time `tauA` is an input, not a prediction.
- The device budget (`SensorBudget`) uses the short-junction model and
  converts the signal to resonator frequency through the Josephson
  inductance at zero phase. `which="I"` is accepted and evaluated at
  the phase of maximum current, but the frequency conversion is still
  that inductance.
- The finite-length occupation sums (`FiniteLJunction`) count bound
  levels only; `occupation_heat_capacities` gives the size of the
  continuum part at one phase (the tests check its sign and size only
  for Ti/Al/Au).
- `JunctionModel.current_phase` (and so `Ic`, `calibrate` and the
  `Ic` of `junction_properties`) still uses bound levels plus the
  continuum on an energy grid, differentiated on the phase grid. It
  differs from the exact Matsubara sum (`cpr_matsubara`) by about 5e-4
  of `Ic` away from zero phase, and its two end points (`phi = 1e-3`
  and `pi - 1e-3`, one-sided differences) are off by 1 to 2 % of `Ic`
  (zero-length test case). Its maximum lies inside the grid for the
  shipped recipes. Use `cpr_matsubara` where these errors matter. At
  20 mK `Ic` lies 4.2e-4 to 1.8e-3 below the exact maximum
  (`Ic_matsubara`) for four recipes and 1.5e-4 above it for Ti/Nb/NbN.
  For MoRe (the largest `L/xi`, 0.43) the level-based current scatters
  by up to 3 % between neighboring grid phases near its maximum, and
  `Ic` lies 1.7 % above the exact maximum. Since 0.15.0 `calibrate` and
  `junction_properties` use the exact maximum by default, so this
  error no longer enters the calibration; with `method="levels"` it
  does.
- The Matsubara sums still add their terms one by one up to 20 times
  the gap, and that part grows as `1/T`: about 2100 terms per mode for
  MoRe at 20 mK (the full sum of 0.16.0 had 2.1e5); the rest costs at
  most 112 points at any temperature (since 0.17.0). `Ic_matsubara` at
  20 mK took 0.05 s for Ti/Al/Au and 0.19 s for MoRe on a shared
  machine (0.83 s and 7.5 s with 0.16.0).
- `FiniteLJunction` differentiates the levels with a phase step of
  1e-3 rad. Near `phi = pi` for a fully transparent channel
  (`tau = 1`, where a level touches zero energy) the levels have a
  kink, and the derivatives there are not meaningful; none of the
  shipped recipes has `tau = 1`.
- `JunctionModel.cpr_coeffs` is a two-term fit over 0 to 0.76 rad and
  keeps the bias of the neglected higher terms (2 to 6 % in `a3`);
  `cpr_series` gives the exact coefficients.
- The Matsubara sum runs to 2000 times the gap and adds the rest of
  its leading term in closed form; the remainder is about 1e-10
  relative. Since 0.17.0 the part above 20 times the gap is
  integrated instead of summed term by term; the two agree to about
  1e-12 in the tests.
- `fit_ep_coupling` fits one power law with one bath temperature. It
  takes each absorbed power as exact apart from a calibration factor
  common to all points (`power_scale_error`, 0.17.0). A scatter of the
  powers from point to point is not handled: it would need an
  errors-in-variables fit, which this release does not add. The error
  bars are first order: inspect `cov` when `delta` is poorly
  determined.
- The continuum occupation *noise* is not modeled: it would need a
  correlation-time model with material parameters this package does
  not invent (its thermodynamic weight is computed).
- The phonons are one lumped temperature; a non-thermal phonon model has
  no cited parameters at these scales. The two-temperature model needs
  your measured phonon parameters.
- `click_monte_carlo` results are statistics-limited. Since 0.17.0 it
  reports their standard errors (binomial for the two fractions, first
  order for the SNR); the tests compare them with the scatter over 24
  seeds, within 35 %.
- `fit_hmm` models Gaussian readout noise, with one width for both
  states or (since 0.17.0, `equal_noise=False`) one width per state,
  and assumes the upper readout level means "filled". Its
  error bars (`uncertainties`) are the large-sample estimate: the
  tests check their calibration on traces with a few hundred flips;
  with only a handful of flips they are rough. A far outlier no longer
  breaks the computation, but the Gaussian model widens its fitted
  noise to absorb it (one 200-sigma sample in 4000 raised the fitted
  noise from 0.20 to 0.70 in a test trace): remove glitches first.
- `fit_telegraph_psd` can remove the periodogram offset only when you
  give `n_avg` (one number, or since 0.17.0 one per point; without it,
  `S0` and the floor are low by `exp(psi(n) - ln n)` for `n`
  averages). Even with it, the fitted floor kept a bias of about -5 %
  at `n_avg = 2` in the tests (-1 % at 8). With one `n_avg` per point
  for bins that average neighboring frequencies, the model is
  evaluated at the given frequency, not averaged over the bin; keep
  such bins narrow compared with the knee. Without `dt` the fit uses
  the continuous-time Lorentzian and does not model the noise folded
  back from above the Nyquist frequency. With `dt` it does, for
  samples that are values of the signal at single instants (0.16.0)
  or means over each sample interval (`sampling="average"`, 0.17.0).
  A readout that filters the signal in another way before sampling
  (an anti-aliasing filter with a gradual roll-off, for example) has a
  spectrum neither model describes, because the shape of that filter
  belongs to the device; fit only the band where the filter is flat,
  or model it yourself. `n_record` (0.17.0) gives the expected
  periodogram of rectangular segments as `psd_single_sided` makes
  them; tapered or overlapping segments (Welch's method with a window)
  have a different leakage, which is not modeled. The fit treats
  neighboring bins as independent; for records of a few tens of `tau`
  they are not quite, and the tests found the error bars about 30 %
  too large there (128 samples, 15 `tau`).
- `avar_exponential(..., dt)` (0.16.0) is the expected value of
  `allan_variance` for instantaneous samples of an exponentially
  correlated process, and with `sampling="average"` (0.17.0) for
  samples averaged over each interval. The package gives no error bar
  for a measured Allan variance; the scatter grows for windows close
  to the record length (see Example 5). Not done, because an exact
  error bar needs the fourth moments of the process: a formula for
  Gaussian noise exists, but the telegraph signal of a few channels is
  far from Gaussian, and that formula would then give error bars of
  unknown quality.
- `SensorBudget.energy_resolution` assumes an ideal matched filter over
  all frequencies, or (`f_max`, 0.14.0) over the frequencies up to
  `f_max` with nothing above: an ideal low-pass readout. A real
  readout attenuates gradually and may add noise of its own shape;
  model that with `S_ro_y` only where its noise is white.
- `gap_bcs` solves the gap equation with `Delta0 / (kB Tc) = 1.7639`,
  the BCS value `pi e^-gamma = 1.76388` rounded. Its solution would
  close at 1.000013 `Tc` instead of at `Tc`. `gap_bcs` returns 0 from
  `Tc` on, so the gap steps from 0.0063 `Delta0` to 0 there. Close to
  `Tc` this small shift matters: the gap lies above the curve of the
  exact constant by 0.65 % at 0.999 `Tc`, 1.3 % at 0.9995 `Tc` and
  6 % at 0.9999 `Tc` (and by less than 3e-6 below 0.5 `Tc`). The
  constant is kept so that every result below 0.99 `Tc` stays as in
  earlier releases.
- `IcFit.propagate` is first order. It carries only the uncertainty of
  `Ic0`, `Tc` and `tau`; your geometry, the phonon parameters and the
  readout settings enter as exact numbers.
- `markov_dwell_test` looks at two properties of the stays: their
  spread (the dispersion index, `p_value`) and, since 0.17.0, the rank
  correlation of each stay with the next (`p_correlation`). It detects
  several time scales, dead times and stays linked to the one before,
  but not, for example, a link that skips a stay. The simulated
  reference uses the fitted model as it is (the model is not refitted
  to each simulated trace), and the first and last stay of a trace are
  left out. With `n_boot` simulated traces the smallest p-value it can
  report is `4 / (n_boot + 1)` for the dispersion and
  `2 / (n_boot + 1)` for the correlation. The two p-values are
  reported separately; combine them yourself if you use both.
- The greedy temperature design is a good heuristic, not a proof of
  the best subset; `method="exhaustive"` (0.17.0) gives the best
  subset, but only up to 2 000 000 subsets. Both maximize the
  determinant of the information matrix, which is not the same as the
  smallest error bar of one chosen parameter (Example 19).
