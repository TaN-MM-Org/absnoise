# What is in the package

**Junctions and levels**

- `Recipe`, `RECIPES`: a junction design; the six measured recipes of
  Jung et al. (index 0 to 5: Ta/Ti/Au, Ti/Al/Au, Ti/Al(thin),
  Ti/Al(thick), Ti/Nb/NbN, MoRe).
- `abs_energies(phi, tau, c, Delta)`: the exact Andreev levels of one
  channel of finite length, found by solving a closed-form equation.
- `gap_bcs(T, Tc, Delta0)`: the gap `Delta(T)`, from the gap equation
  of BCS theory (the standard Bardeen-Cooper-Schrieffer theory of
  superconductivity) solved numerically, not the common interpolation
  formula. Since 0.12.0 it follows the square-root closing of the gap
  right up to `Tc`.
- `ShortJunction`: the closed-form short-junction model, with levels,
  current-phase relation, `Ic`, `dIdphi0`, occupation sums and
  `temperature_bound`.
- `FiniteLJunction`: the same sums from the exact finite-length
  levels, and `saturation_ratio` (1 means on the bound).
- `JunctionModel`, `junction_properties`: the full mode-summed model
  of a recipe, including states above the gap (the continuum),
  calibrated to the measured `Ic` at 20 mK. Since 0.13.0,
  `JunctionModel.cpr_series` (exact `I'(0)` and phase-cubic term) and
  `JunctionModel.cpr_matsubara` (the current-phase relation) evaluate
  the same model as a sum over Matsubara frequencies; since 0.14.0,
  `JunctionModel.Ic_matsubara` gives its exact critical current, and
  `calibrate` and `junction_properties` take `method="matsubara"`.
  Since 0.17.0 these sums add the terms one by one only up to 20 times
  the gap and integrate the rest, 8 to 70 times faster at 20 mK.
- `continuum_share`, `occupation_heat_capacities`: how much of the
  current, and of the occupation heat capacity, comes from the
  continuum.

**Graphene thermal model** (`materials`)

- `carrier_density`, `fermi_energy`, `dos_ef`, `n_modes`: electron
  density from the gate voltage, and quantities derived from it.
- `heat_capacity`, `ep_power`, `gth`: electron heat capacity,
  electron-phonon cooling power and thermal conductance.
- `steady_temperature`: the electron temperature at which cooling
  balances a steady absorbed power (readout self-heating).
- `fit_ep_coupling`, `EPCouplingFit`, `ep_temperature` (0.13.0): fit
  the cooling law to a measured heating curve; the fit result (with
  `G` and `propagate`); the model curve. Since 0.17.0 the fit takes the
  uncertainty of the heater calibration (`power_scale_error`).

**Occupation noise**

- `channel_generator`, `sigma_spectrum`: the four-state master
  equation of one channel (the equations for how the probabilities of
  its four occupation states change in time), with single and pair
  processes, and its exact spectrum.
- `tau_activated`, `noneq_penalty`: an energy-dependent (thermally
  activated) correlation time, and the resolution penalty of an excess,
  non-equilibrium occupation.
- `telegraph_traces`, `psd_single_sided`, `flip_probabilities`:
  Monte Carlo telegraph signals (exact at any time step), their
  periodogram, and the exact per-sample flip probabilities.
- `allan_variance`, `avar_exponential`, `avar_white`: the Allan
  variance of data, and its closed forms for exponentially correlated
  and white noise (`avar_exponential` is accurate for any averaging
  time since 0.12.0, and with `dt` since 0.16.0 gives the expectation
  of `allan_variance` for data sampled every `dt`; with
  `sampling="average"` since 0.17.0, for a readout that averages over
  each sample interval).
- `modified_allan_variance(x, dt, m_list=None)` and
  `hadamard_variance(x, dt, m_list=None)` (new in 0.18.0): the modified
  Allan variance (it tells white from flicker phase noise) and the
  overlapping Hadamard variance (blind to a linear drift), with the
  formulas of NIST SP 1065; both equal `allantools` to rounding in the
  tests.
- `stability_edf(kind, n, m_list, autocov)` (new in 0.18.0): the exact
  mean and standard deviation of an Allan, modified Allan or Hadamard
  estimate from `n` samples of stationary Gaussian noise with the
  autocovariance you give (a white floor, the exponentially correlated
  occupation noise, or any other), and its equivalent degrees of
  freedom; `stability_interval(value, edf, level)` gives the
  chi-squared confidence interval (example 21).

**Device budget and single photons**

- `SensorBudget`: one recipe as a detector, with `dT_andreev`,
  `dT_phonon`, `freq_noise_spectrum`, `energy_resolution`,
  `energy_resolution_analytic_A`, `nep_spectrum`, plus `Ce`, `Gep`,
  `tau_th`, `LJ` and `participation` (the share of the resonator's
  inductance that the junction supplies). Since 0.14.0
  `energy_resolution` takes a readout bandwidth `f_max`, and
  `bandwidth_for_resolution` returns the bandwidth a target
  resolution needs.
- `matched_filter_sigma(P, Q, W, tau_th, tauA, f_max=None)`: the
  closed-form energy resolution behind `energy_resolution`, from the
  three noise levels of `nep_spectrum` (phonon, occupation, readout)
  at zero frequency, for an unlimited band or up to `f_max`.
- `matched_Tc`, `matched_recipe`: the matched-level design.
- `click_template`, `click_monte_carlo`: the response to one photon,
  noiseless and with noise (with the standard errors of the Monte
  Carlo results since 0.17.0).
- `two_temperature_click`, `total_energy`: the same with a heated
  local phonon bath, and its conserved energy.

**From measured data**

- `fit_ic_curve`, `IcFit`, `ic_model`: the Ic(T) fit, its result
  (with `to_recipe`, and `propagate` for error bars on anything
  computed from the fitted junction), and the model curve.
- `fit_telegraph_psd`, `TelegraphPSDFit`, `telegraph_psd_model`: the
  noise-spectrum fit, its result (with the covariance `cov` since
  0.14.0), and the model spectrum. Since 0.16.0 all three take the
  sample interval `dt` of the trace, and then use the spectrum of the
  sampled process, folded-back noise included. Since 0.17.0 they also
  take `sampling="average"` (a readout that averages over each sample
  interval) and `n_record` (the expected periodogram of a finite
  record), and the fit takes `n_avg` with one value per point.
- `fit_hmm`, `TelegraphHMM`: the readout-trace decoder
  (`posterior`, `viterbi`, `forward_backward`, `rates`, `from_rates`,
  and `uncertainties`, `score`, `loglik` for error bars). Since 0.17.0
  with one noise width for both states or one for each
  (`equal_noise=False`).
- `markov_dwell_test`, `dwell_times`: does a decoded trace follow the
  single-rate telegraph model (the spread of the stays, and since
  0.17.0 the correlation of successive stays)? And the stays in each
  state.
- `load_ic_csv`, `save_ic_csv` (header `T_K,Ic_A` or
  `T_K,Ic_A,sigma_Ic_A`), `load_trace_csv`, `save_trace_csv` (header
  `t_s,y`), `validate_ic_data`: the file formats and unit checks.

**Planning**

- `plan_ic_measurement`, `design_ic_temperatures`: planned Ic(T)
  error bars, and which temperatures to measure (greedy, or since
  0.17.0 the best subset by checking all of them).
- `psd_band_for_tau`, `plan_psd_measurement`, `averages_for_tau`: the
  frequency band, the planned spectrum-fit error bars, and the number
  of averages for a target error on `tau` (the last two also for a
  sampled spectrum, with `dt`, since 0.16.0, and with `sampling` and
  `n_record` since 0.17.0).

**Constants**: `HBAR`, `KB`, `E_CHARGE`, `H_PLANCK`, `PHI0`, `EPS0`
(CODATA 2018) and `V_F` (graphene Fermi velocity, 1.0e6 m/s).

Each function's docstring (`help(absnoise.fit_ic_curve)`, for example)
gives its inputs, units and conventions.
