#!/usr/bin/env python3
# -*- coding: UTF-8 -*-
#----------------------------------------------------------------
# This script is used for calculating the quantum 
# tunneling correction factors of reaction rates.
# J. T. Fermann and S. Auerbach, J. Chem. Phys. 112, 6787 (2000).
#----------------------------------------------------------------
import numpy as np
import argparse
import yaml
import warnings
import time
from scipy.constants import physical_constants
from scipy.integrate import quad

# Physical constants
h = physical_constants["Planck constant"][0]
kB = physical_constants["Boltzmann constant"][0]
e = physical_constants["elementary charge"][0]
# The difference of the result between the article and our script 
# may come from the rounding error.
#h = float(f"{h:.2g}")
#kB = float(f"{kB:.2g}")
#e = float(f"{e:.2g}")

def load_input_from_yaml():
    with open("qtst_rates.yaml", "r") as f1:
        rate_data = yaml.safe_load(f1)
    deltaE0 = rate_data["deltaE0_with_zpe (eV)"]
    corrected_rates = rate_data["corrected_k0s (Quantum oscillator (THz))"]
    with open("qtst_input.yaml", 'r') as f2:
        input_data = yaml.safe_load(f2)
    # Read the input parameters.
    i_omega = np.float64(input_data["i_omega"]*10**12)
    down_limit = input_data.get("down_limit", -np.inf)
    temperatures = input_data.get("temperatures", [300])
    
    return deltaE0, corrected_rates, i_omega, down_limit, temperatures

def tunneling_correction(T, deltaE0_eV, i_omega, down_limit):
    of_warning = False
    beta = 1 / (T * kB)
    i_energy = h * i_omega
    deltaE0 = deltaE0_eV * e

    theta_up_limit = np.pi * deltaE0 / i_energy

    def integrand(theta):
        return 0.5 * np.exp(beta * i_energy * theta / np.pi) * (np.cosh(theta)**-2)

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        result, abserr = quad(integrand, down_limit, theta_up_limit, epsabs=1e-10, epsrel=1e-10)
        for warn in w:
            if issubclass(warn.category, RuntimeWarning) and "overflow encountered in cosh" in str(warn.message):
                of_warning = True
                
    surf_term = np.exp(beta * deltaE0) / (1 + np.exp(2 * np.pi * deltaE0 / i_energy))
    gamma = result + surf_term

    return gamma, abserr, of_warning

def crossover_temperature(deltaE0_eV, i_omega):
    i_energy = h * i_omega
    deltaE0 = deltaE0_eV * e
    numerator = i_energy * deltaE0
    denominator = kB * (2 * np.pi * deltaE0 - i_energy * np.log(2))
    return numerator / denominator

def save_to_yaml(deltaE0, i_omega, down_limit, temperatures, corrections, errors, rates_with_tunneling_correction, Tc):
    data = {
        "input_parameters": {
            "deltaE0_with_zpe (eV)": float(deltaE0),
            "i_omega (THz)": float(i_omega/(10**12)),
            "down_limit": str(down_limit)
        },
        "results": {
            "tunneling_corrections": {T: float(val) for T, val in zip(temperatures, corrections)},
            "integration_errors": {T: float(val) for T, val in zip(temperatures, errors)},
            "rate_with_tunneling_correction (THz)": rates_with_tunneling_correction,
            "crossover_temperature (K)": float(Tc)
        }
    }

    with open("qtst_tunneling.yaml", "w") as f:
        yaml.dump(data, f, sort_keys=False)

def main():
    start_time = time.perf_counter()
    print("-----------------Tips-----------------------")
    print("------------I hope you know-----------------")
    print("----------what you are doing----------------")
    print("--The tunnling correction is only need for--")
    print("--------Hydrogen and its Isotopes-----------")

    deltaE0, corrected_rates, i_omega, down_limit, temperatures= load_input_from_yaml()

    corrections = []
    errors = []
    overflows = []
    for T in temperatures:
        gamma, err, of_warning = tunneling_correction(T, deltaE0, i_omega, down_limit)
        corrections.append(gamma)
        errors.append(err)
        overflows.append(of_warning)
        
    Tc = crossover_temperature(deltaE0, i_omega)
    rates_with_tunneling_correction = {T: float(corrected_rates[T] * gamma) for T, gamma in zip(temperatures, corrections)}
    save_to_yaml(deltaE0, i_omega, down_limit, temperatures, corrections, errors, rates_with_tunneling_correction, Tc)

    print(f"\n+++Results written to qtst_tunneling.yaml+++")
    
    if True in overflows:
        print("\n!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
        print("------------overflow warning----------------")
        print("------Please increase the down_limit--------")
        print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")

    end_time = time.perf_counter()
    print(f"\nTime cost: {end_time - start_time:.4f} s")
if __name__ == "__main__":
    main()