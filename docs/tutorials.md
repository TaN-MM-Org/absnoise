# Tutorials

Three end-to-end scripts in the `examples/` folder go from synthetic
"measured" data (fixed seeds, illustrative true values) to a final
result with error bars. Each prints a short summary; the test suite
runs all three and checks every printed number against the output
below.

**`examples/tutorial_detector_budget.py`** (a few seconds): an Ic(T)
curve and a heating curve, fitted with `fit_ic_curve` and
`fit_ep_coupling`, give the junction and its cooling law; the detector
budget built from them gives the thermal time, the phonon NEP and the
energy resolution. The error bars of both fits are carried through
with `propagate` and added in quadrature (the two curves are
independent measurements).

```
Ic(T) fit:   Ic0 = 2.006 +- 0.006 uA, Tc = 0.7514 +- 0.0022 K, tau = 0.793 +- 0.013
heating fit: Sigma = 2.51 +- 0.06 W m^-2 K^-delta, delta = 2.991 +- 0.020, chi2 = 6.6 for 13 dof
budget at T = 0.200 K, tauA = 1 us (illustrative):
  thermal time tau_th = 0.69 +- 0.01 ns
  phonon NEP = 5.19e-19 +- 0.02e-19 W/sqrt(Hz)
  energy resolution = 1.998e-22 J +- 0.014e-22 (Ic fit) +- 0.009e-22 (heating fit)
                    = 1.998e-22 +- 0.016e-22 J, the energy of a 301 +- 2 GHz photon
```

**`examples/tutorial_readout_trace.py`** (about 10 s): a noisy readout
trace of one Andreev level. The decoder gives the occupation and the
correlation time with error bars, `markov_dwell_test` checks the
single-rate model, the noise spectrum of the same record gives a
second estimate of the correlation time, and the occupation-noise
temperature resolution of Ti/Al/Au at 0.3 `Tc` follows for that
correlation time. It scales exactly as `sqrt(tauA)`: Example 1 gives
40.48 uK for 1 us, and 40.48 uK times `sqrt(998)` is 1279 uK. Both
estimates of the correlation time come from the same record, so the
"difference" line is a loose consistency check, not a test.

```
decoder:  f = 0.301 +- 0.011, tauA = 0.998 +- 0.031 ms (EM iterations: 6)
model check: p = 0.92 (dispersion 0.90 empty, 0.93 filled; 637 and 638 stays)
spectrum: tauA = 0.974 +- 0.033 ms (chi2 = 1993 for 2045 dof)
difference decoder - spectrum: 0.5 error bars
Ti/Al/Au at 0.225 K: dT_A in 1 s = 1279.01 +- 20.03 uK for tauA = 0.998 ms
```

**`examples/tutorial_readout_bandwidth.py`** (new in 0.14.0, a few
seconds): how much readout bandwidth a junction calorimeter needs. A
synthetic noise record of the resonator frequency (occupation noise of
Ti/Al/Au at 0.3 `Tc` with `tauA` = 1 us, plus a white readout floor)
is averaged into a spectrum of 32 segments and fitted with
`fit_telegraph_psd(..., n_avg=32)`. The fit gives `tauA`, the floor
and the plateau; the plateau is checked against the budget's own
prediction. The energy resolution then follows for an unlimited band
and for readout bandwidths of 1, 3 and 10 MHz, together with the
bandwidth that brings it within 10 % of the unlimited value. The error
bars come from the fit's covariance of `tauA` and the floor
(`TelegraphPSDFit.cov`, new in 0.14.0), carried through along its
principal axes.

```
spectrum fit: tauA = 1.023 +- 0.021 us, floor = 5.58e-15 +- 0.02e-15 1/Hz, chi2 = 2820 for 2946 dof
plateau S0 = 1.747e-13 +- 0.056e-13 1/Hz, budget prediction 1.682e-13 (1.2 error bars apart)
energy resolution, unlimited band: 2.751e-21 +- 0.043e-21 J
readout bandwidth  1 MHz: 3.735e-21 +- 0.046e-21 J (1.36 times the unlimited value)
readout bandwidth  3 MHz: 3.035e-21 +- 0.044e-21 J (1.10 times the unlimited value)
readout bandwidth 10 MHz: 2.826e-21 +- 0.043e-21 J (1.03 times the unlimited value)
bandwidth for 1.1 times the unlimited value: 3.08 +- 0.03 MHz
```
