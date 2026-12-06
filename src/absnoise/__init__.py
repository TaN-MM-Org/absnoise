"""absnoise: Andreev-bound-state occupation noise in proximity Josephson junctions.

Computes the Andreev level structure of ballistic proximity Josephson
junctions (exact finite-length solver and closed-form short-junction
ensemble), the intrinsic occupation-noise limit of Andreev thermometry
(Cauchy-Schwarz bound over channels), master-equation and Monte Carlo
noise spectra, and device-level detector budgets: temperature resolution,
resonator frequency-noise spectra, and matched-filter calorimetric energy
resolution.

Methodological basis: T. M. Mahim, A. S. M. Mohsin and M. M. Rahman,
"Andreev occupation noise sets the sensitivity limit of proximity
Josephson thermal detectors" (manuscript; code and data:
github.com/Tanvir-Mahmud-Mahim/andreev-occupation-noise); measured
junction recipes from W. Jung et al., Phys. Rev. Applied 26, 014078
(2026) (arXiv:2503.06850).
"""
from .constants import HBAR, KB, E_CHARGE, H_PLANCK, PHI0, EPS0, V_F
from .materials import (RECIPES, Recipe, carrier_density, dos_ef,
                        ep_power, fermi_energy, gth, heat_capacity,
                        n_modes, steady_temperature)
from .levels import (JunctionModel, abs_energies, continuum_share,
                     gap_bcs, junction_properties,
                     occupation_heat_capacities)
from .shortjunction import ShortJunction
from .finitelength import FiniteLJunction
from .master import (channel_generator, noneq_penalty, sigma_spectrum,
                     tau_activated)
from .telegraph import (flip_probabilities, psd_single_sided,
                        telegraph_traces)
from .allan import allan_variance, avar_exponential, avar_white
from .stability import (hadamard_variance, modified_allan_variance,
                        stability_edf, stability_interval)
from .budgets import SensorBudget, matched_filter_sigma
from .click import (click_monte_carlo, click_template, matched_Tc,
                    matched_recipe)
from .twotemp import total_energy, two_temperature_click

from .decode import TelegraphHMM, dwell_times, fit_hmm, markov_dwell_test
from .lab import (averages_for_tau, design_ic_temperatures,
                  plan_ic_measurement, plan_psd_measurement,
                  psd_band_for_tau)
from .icfit import IcFit, fit_ic_curve, ic_model
from .psdfit import TelegraphPSDFit, fit_telegraph_psd, telegraph_psd_model
from .data import (load_ic_csv, load_trace_csv, save_ic_csv,
                   save_trace_csv, validate_ic_data)
from .thermalfit import EPCouplingFit, ep_temperature, fit_ep_coupling

__version__ = "0.18.0"
__all__ = [
    "Recipe", "RECIPES", "carrier_density", "fermi_energy", "dos_ef",
    "heat_capacity", "ep_power", "gth", "n_modes", "steady_temperature",
    "abs_energies", "gap_bcs", "JunctionModel", "junction_properties",
    "continuum_share", "occupation_heat_capacities",
    "ShortJunction", "FiniteLJunction",
    "channel_generator", "sigma_spectrum", "tau_activated",
    "noneq_penalty", "telegraph_traces", "psd_single_sided",
    "flip_probabilities",
    "allan_variance", "avar_exponential", "avar_white",
    "modified_allan_variance", "hadamard_variance", "stability_edf",
    "stability_interval",
    "SensorBudget", "matched_filter_sigma",
    "TelegraphHMM", "fit_hmm", "dwell_times", "markov_dwell_test",
    "IcFit", "fit_ic_curve", "ic_model",
    "TelegraphPSDFit", "fit_telegraph_psd", "telegraph_psd_model",
    "load_ic_csv", "save_ic_csv", "load_trace_csv", "save_trace_csv",
    "validate_ic_data",
    "EPCouplingFit", "fit_ep_coupling", "ep_temperature",
    "matched_Tc", "matched_recipe", "click_template",
    "click_monte_carlo", "two_temperature_click", "total_energy",
    "HBAR", "KB", "E_CHARGE", "H_PLANCK", "PHI0", "EPS0", "V_F",
    "plan_ic_measurement", "design_ic_temperatures",
    "psd_band_for_tau", "plan_psd_measurement", "averages_for_tau",
]
