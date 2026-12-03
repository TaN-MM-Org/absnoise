# Words, units and conventions

## A short guide to the words used here

**The junction**

- **Superconducting gap** (`Delta`): the energy a superconductor
  needs to break a pair of electrons. It shrinks as the temperature
  rises and closes at the **critical temperature** `Tc`. Here the gap
  is the one the superconductor induces in the junction (the
  "proximity gap"), taken as `Delta = 1.764 kB Tc` at zero temperature.
- **Phase** (`phi`): the phase difference across the junction, in
  radians. The supercurrent depends on it (the **current-phase
  relation**); the largest supercurrent is the **critical current**
  `Ic`.
- **Andreev levels**: discrete energy levels inside the gap that
  carry the supercurrent. Their energies depend on the phase.
- **Transparency** (`tau`, between 0 and 1): how easily electrons
  pass the contacts. `tau = 1` is a perfectly clean contact.
- **Channel**: one of the separate paths (quantum modes) that
  electrons can take across the junction; a wide junction has many.
- **Short junction**: a junction much shorter than the
  superconducting **coherence length** `xi` (roughly, how far the
  electron pairing of the superconductors reaches into the normal
  conductor). Then each channel has one level, `E = Delta sqrt(1 - tau sin^2(phi/2))`. For a longer junction
  the package solves the exact levels.
- **Recipe**: one junction design, given by its materials, `Tc`, size, gate
  voltage, transparency, measured critical current and resistance.
- **Matsubara sum**: a standard way to write a thermal quantity as a
  sum over the frequencies `(2n+1) pi kB T / hbar` (n = 0, 1, 2, ...).
  For a junction it gives the free energy of the levels and of the
  continuum together, without finding the levels.

**The noise**

- **Occupation**: whether a level holds an extra electron-like
  excitation (a quasiparticle). It flips between filled and empty at
  random: a **telegraph** signal.
- **Correlation time** (`tauA`): how long an occupation typically
  lasts before it changes. The package does not predict `tauA`; you
  supply it, or measure it with the fitting tools.
- **Power spectral density (PSD)**: how the noise power is spread over
  frequency. A telegraph signal has a **Lorentzian** spectrum: flat up
  to a **knee** at `1/(2 pi tau)`, then falling. **White noise** has
  the same density at all frequencies. A **periodogram** is the PSD
  estimated from one recorded trace; averaging many periodograms
  reduces their scatter.
- **Sampling**: a recorded trace holds the signal at times spaced by
  the sample interval `dt`. The highest frequency such a trace can
  show is the **Nyquist frequency** `1/(2 dt)`. Noise at higher
  frequencies does not vanish: it reappears at lower frequencies in
  the spectrum of the samples (**aliasing**, or folding back).
- **Monte Carlo**: a simulation driven by random numbers, used here
  to generate example noise traces and check the formulas against
  them.
- **Heat capacity**: energy needed to warm something by 1 K. `C_e`
  is that of the junction's electrons; `C_A` is the part that comes
  from the Andreev occupations.
- **Thermal conductance** `G` and **thermal time** `tau_th = C_e / G`:
  how fast the electrons lose heat to the crystal lattice (the
  **phonons**). Random heat exchange with the phonons causes
  **phonon thermal-fluctuation noise** (TFN), the classic noise limit
  of a thermal detector.
- **Cauchy-Schwarz bound**: the package's lower limit on the
  temperature error from occupation noise,
  `var(T) >= 2 kB T^2 tauA / (C_A t)` for averaging time `t`. A
  uniform short junction reaches it exactly.

**The detector**

- **Readout**: the junction ends a microwave resonator. A change in
  temperature changes the junction's **Josephson inductance** `L_J`,
  which moves the resonance frequency. `y` is the fractional frequency
  shift. Two readouts are named by `which`: `"L"` (the inductance at
  phase near 0; the default of the device budget) and `"I"` (the
  supercurrent at the phase where it is largest).
- **Noise-equivalent power (NEP)**: the input power that would give a
  signal as large as the noise in a 1 Hz bandwidth (half a second of
  averaging, with the convention below), in W/sqrt(Hz). Smaller is
  better.
- **Energy resolution**: the uncertainty (one standard deviation)
  with which a deposited energy, for example one photon, can be
  measured, using the best ("matched") filter. Smaller is better.
- **Allan variance**: a measure of how much a reading changes from
  one averaging window to the next. It shows how long averaging still
  helps.
- **Hidden Markov model (HMM)**: a statistical model of a hidden
  two-state signal seen through noise. Used here to recover the
  occupation from a noisy readout trace.

## Install

```
pip install absnoise
```

It needs Python 3.9 or newer, NumPy 1.24 or newer and SciPy 1.10 or
newer. The optional extra `absnoise[plot]` installs matplotlib; no part
of the package imports it. For development: clone the repository and
run `pip install -e .[test]`, then `pytest`.

## Units and conventions

- SI units throughout: kelvin, joules, seconds, amperes, hertz, meters.
  Phases are in radians.
- Spectra are **single-sided** (positive frequencies only). With this
  convention, the variance of a `t`-second average of white noise with
  spectral density `S` is `S / (2 t)`, and a Lorentzian with variance
  `var` and correlation time `tau` has plateau `S(0) = 4 var tau`.
- The shipped constants (`KB`, `HBAR`, ...) are CODATA 2018 values.
- Graphene thermal parameters follow Lee et al. (see
  [Where it comes from](../README.md#where-it-comes-from)): by default the
  electron-phonon cooling power is `P = Sigma A (Te^3 - Tp^3)` with
  `Sigma = 2.0 W m^-2 K^-3`.
