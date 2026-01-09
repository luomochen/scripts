#!/usr/bin/env python3
#--------------------------------------------------
# Merge multiple QTST barriers by parallel rate rule:
# 1/k_total = 1/k1 + 1/k2 + ...
#--------------------------------------------------
import yaml
import argparse
import numpy as np

def extract_barrier_rates(barrier_data, barrier_id):
    """
    Extract rates for a specific barrier by its id.
    """
    # Find the barrier with the specified id.
    for item in barrier_data:
        if item.get('id') == barrier_id:
            rates = np.array(list(item['rates_in_temperature'].values()), dtype=float)
            corrected = np.array(list(item['corrected_rates_in_temperature'].values()), dtype=float)
            both = np.array(list(item['both_corrected_rates_in_temperature'].values()), dtype=float)
            return rates, corrected, both
    raise ValueError(f"Barrier with id={barrier_id} not found!")

def reciprocal_func(arr):
    """Compute harmonic mean for rates: 1/k_tot = sum(1/ki)."""
    return np.divide(1, arr, out=np.zeros_like(arr, dtype=float), where=arr!=0)

def merge_barriers(barrier_data, merge_id_list):
    """
    Merge any number of barriers for:
    - rates_in_temperature
    - corrected_rates_in_temperature
    - both_corrected_rates_in_temperature
    """
    merged_rates = merged_corrected = merged_both = None
    for barrier_id in merge_id_list:
        rates, corrected, both = extract_barrier_rates(barrier_data, barrier_id)
        if merged_rates is None:
            merged_rates = reciprocal_func(rates)
            merged_corrected = reciprocal_func(corrected)
            merged_both = reciprocal_func(both)
        else:
            merged_rates += reciprocal_func(rates)
            merged_corrected += reciprocal_func(corrected)
            merged_both += reciprocal_func(both)

    merged_rates = reciprocal_func(merged_rates)
    merged_corrected = reciprocal_func(merged_corrected)
    merged_both = reciprocal_func(merged_both)
    return merged_rates, merged_corrected, merged_both

def main():
    parser = argparse.ArgumentParser(description="Merge multiple QTST barriers by harmonic rule.")
    parser.add_argument("--merge-ids", nargs="+", type=int, required=True,
                        help="List of barrier IDs to merge, e.g. --merge-ids 1 2 3")
    parser.add_argument("--input", default="qtst_rates.yaml", help="Input YAML file (default: qtst_rates.yaml)")
    parser.add_argument("--output", default="qtst_rates_merge.yaml", help="Output YAML file (default: qtst_rates_merge.yaml)")
    args = parser.parse_args()

    # Load barrier data from input YAML file.
    with open(args.input, 'r') as f:
        data = yaml.safe_load(f)
    barrier_data = data.get('barrier_data', [])
    merged_rates, merged_corrected, merged_both = merge_barriers(barrier_data, args.merge_ids)

    merged_data = {
        'id': "merged_" + "_".join(map(str, args.merge_ids)),
        'merged_rates_in_temperature': merged_rates.tolist(),
        'merged_corrected_rates_in_temperature': merged_corrected.tolist(),
        'merged_both_corrected_rates_in_temperature': merged_both.tolist()
    }

    with open(args.output, 'w', encoding='utf-8') as f:
        yaml.dump(merged_data, f, sort_keys=False)

if __name__ == "__main__":
    main()