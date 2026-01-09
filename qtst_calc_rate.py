#!/usr/bin/env python
# -*- coding: UTF-8 -*-
#--------------------------------------------------
# This script is used for calculating the reaction
# rate from processed rate yaml file.
#--------------------------------------------------
import os
import re
import yaml
import time
import argparse
import numpy as np
from scipy.constants import physical_constants

# Physical constants.
h = physical_constants["Planck constant"][0]
h_in_eV_s = physical_constants["Planck constant in eV s"][0]
kB = physical_constants["Boltzmann constant"][0]
k_B_eV_per_K = physical_constants["Boltzmann constant in eV/K"][0]

def load_input_from_yaml(filepath):
    with open(filepath, 'r') as f:
        data = yaml.safe_load(f)

    # Read the input parameters.
    temperatures = data.get("temperatures", [300])
    barrier_dft = float(data["deltaE0"])
    return temperatures, barrier_dft

def imag_freq_check(saddle_fi, stable_fi):
    """Avoid incorrect saddle points with more than one large imaginary frequency.
    If there is no second imaginary frequency, just ignore.
    """
    print(f"\nsaddle has {len(saddle_fi)} imaginary frequency(s).")
    print(f"stable has {len(stable_fi)} imaginary frequency(s).")
    print("\n--------------------Tips--------------------") 
    print("----The defect causing symmetry breaking----") 
    print("--may lead to small imaginary frequencies---")
    print("------------We can ignore them--------------")
    if len(saddle_fi) != len(stable_fi) + 1:
        raise ValueError("Saddle points only should have one imaginary frequency.")
    else:
        print("\n------Imaginary frequency check passed------")

def zero_point_energy(freq_THz):
    """
    Compute total zero-point energy (ZPE) from vibrational frequencies (THz).
    ZPE = 0.5 * h * nu
    """
    freq_Hz = freq_THz * 1e12
    zpe = 0.5 * h_in_eV_s * freq_Hz
    return zpe.sum()

def quantum_correction(freq_THz, T):
    """
    Compute quantum statistical correction factor at temperature T (K).
    sinh(h$/mu/$2kT) / (h$/mu$/2kT)
    """
    freq_Hz = freq_THz * 1e12
    x = 0.5 * h * freq_Hz / (kB * T)
    return np.sinh(x) / x

def jump_freq(stable_f, saddle_f):
    """
    Calculate raw TST reaction rate constant k0 using frequency ratios.
    """
    log_k0 = np.sum(np.log(stable_f)) - np.sum(np.log(saddle_f))
    return np.exp(log_k0)

def jump_freq_zpe_correction(stable_f, saddle_f, T):
    """
    Calculate quantum correction factor to k0 at temperature T.
    """
    stable_corr = quantum_correction(stable_f, T)
    saddle_corr = quantum_correction(saddle_f, T)
    log_corr = np.sum(np.log(stable_corr)) - np.sum(np.log(saddle_corr))
    return np.exp(log_corr)

def Arrhenius(T, k0, deltaE0):
    return k0*np.exp(-deltaE0/k_B_eV_per_K/T)

def get_calculated_point():
    """Find the frequecny file in the folder, such as stabel_f.yaml, stable_1_f.yaml,
    saddle_f.yaml, saddle_fi_1.yaml
    """
    files = os.listdir()
    stable_pattern = re.compile(r"^(stable.*?)_f\.ya?ml$")
    saddle_pattern = re.compile(r"^(saddle.*?)_f\.ya?ml$")

    stable_list = []
    saddle_list = []

    for f in files:
        if match := stable_pattern.match(f):
            stable_list.append(match.group(1))
        elif match := saddle_pattern.match(f):
            saddle_list.append(match.group(1))
    return stable_list, saddle_list

def load_freq(name):
    """Load processed frequency file.
    """
    with open(f"{name}_f.yaml", 'r', encoding="utf-8") as f:
        f_data = np.array(yaml.safe_load(f))
    with open(f"{name}_fi.yaml", 'r', encoding="utf-8") as f:
        fi_data = np.array(yaml.safe_load(f))
    return f_data, fi_data

def main():
    start_time = time.perf_counter()
    # The user can disignate the input file name.
    parser = argparse.ArgumentParser(description="Run tunneling correction using YAML input.")
    parser.add_argument("--input", type=str, default="qtst_input.yaml", help="Path to input YAML file.")
    parser.add_argument("--stable", type=str, help="Path to YAML file with frequency of stable point.")
    parser.add_argument("--saddle", type=str, help="Path to YAML file with frequency of saddle point.")
    args = parser.parse_args()

    temperatures, barrier_dft = load_input_from_yaml(args.input)
    stable_dirs, saddle_dirs = get_calculated_point()
    print(f"{', '.join(stable_dirs)}, found.")
    print(f"{', '.join(saddle_dirs)}, found.")
    if not stable_dirs or not saddle_dirs:
        raise RuntimeError("No *_f.yaml files found.")
    if len(stable_dirs) == 1:
        stable = stable_dirs[0]
    elif args.stable is not None:
            stable = args.stable
    else:
        raise ValueError("More than one frequency files was found, please designate them.")
    if len(saddle_dirs) == 1:
        saddle = saddle_dirs[0]
    elif args.saddle is not None:
        saddle = args.saddle
    else:
        raise ValueError("More than one frequency files was found, please designate them.")
    
    stable_f, stable_fi = load_freq(stable)
    zpe_stable = zero_point_energy(stable_f)
    saddle_f, saddle_fi = load_freq(saddle)
    zpe_saddle = zero_point_energy(saddle_f)
    
    imag_freq_check(saddle_fi, stable_fi)
    zpe_corr = zpe_saddle - zpe_stable

    k0 = jump_freq(stable_f, saddle_f)
    
    correction_factors = {}
    k0s_in_tem = {}
    corrected_k0s_in_tem = {}
    for T in temperatures:
        corr = jump_freq_zpe_correction(stable_f, saddle_f, T)
        correction_factors[T] = float(corr)
        k0s_in_tem[T] = float(Arrhenius(T, k0, barrier_dft))
        corrected_k0s_in_tem[T] = float(Arrhenius(T, k0 * corr, barrier_dft))
    output_data = {
        "stable": stable,
        "saddle": saddle,
        "deltaE0 (eV)": float(barrier_dft),
        "deltaE0_with_zpe (eV)": float(barrier_dft + zpe_corr),
        "zpe_correction (eV)": float(zpe_corr),
        "k0 (Classical TST rate constant (THz))": float(k0),
        "quantum_corrections": correction_factors,
        "k0s (Classical TST rate constant in different temperatures (THz))": k0s_in_tem,
        "corrected_k0s (Quantum oscillator (THz))": corrected_k0s_in_tem
    }

    with open("qtst_rates.yaml", "w", encoding="utf-8") as f:
        yaml.dump(output_data, f, allow_unicode=True, sort_keys=False)

    print("\n++++++Results saved to qtst_rates.yaml++++++")
    end_time = time.perf_counter()
    print(f"\nTime cost: {end_time - start_time:.4f} s")

if __name__ == "__main__":
    main()