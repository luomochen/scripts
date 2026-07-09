#!/usr/bin/env python3
# -*- coding: UTF-8 -*-
#-----------------------------------------------------------------
# This script is used to find equivalent sites in a primitive cell.
#-----------------------------------------------------------------
import yaml
import argparse
import numpy as np
from ase import spacegroup
from ase import Atoms
from ase.io import vasp

def load_supercell_data(filename="supercell.yaml") -> tuple:
    """
    Load supercell data from YAML file.
    
    Parameters:
    -----------
    filename: str
    
    Returns:
    --------
        pstruc_file: str, path to primitive structure file
        P: np.ndarray, supercell matrix
    """
    with open(filename, 'r') as f:
        data = yaml.safe_load(f)
        pstruc_file = data["primitive_structure_file"]
        P = np.array(data["supercell_matrix"])
    return pstruc_file, P

def back_to_cell(direct: np.ndarray) -> np.ndarray:
    """
    Wrap direct coordinates into [0,1).
    direct: np.ndarray
    Returns:
        np.ndarray: wrapped direct coordinates
    """
    return np.mod(direct, 1.0)

def find_equivalent_site(site) -> None:
    """Read the primitive cell and Find the equivalent
    sites of designated site.
    """
    pstruc_file, P = load_supercell_data()
    primitive_cell = vasp.read_vasp(pstruc_file)
    sg = spacegroup.get_spacegroup(primitive_cell)
    transformed_site = back_to_cell(site@P)
    sites, kinds = sg.equivalent_sites(transformed_site)
    print(f"Discovered {len(sites)} equivalent sites for the site {site} in the primitive cell.")
    equal_sites = Atoms(['H'] * len(sites), scaled_positions=sites, 
    cell=primitive_cell.cell, pbc=True)
    marked_primitive = primitive_cell + equal_sites
    vasp.write_vasp('equal_sites.vasp', equal_sites, direct=True, wrap=True)
    vasp.write_vasp('marked_primitive.vasp', marked_primitive, direct=True, wrap=True)

def main():
    parser = argparse.ArgumentParser(description='Find equivalent sites in primitive cell.')
    parser.add_argument('-s', "--site", type=float, nargs=3,
                        help='Direct coordinates of the site (3 values).')
    args = parser.parse_args()
    site = np.array(args.site, dtype=float)
    find_equivalent_site(site)

if __name__ == "__main__":
    main()
