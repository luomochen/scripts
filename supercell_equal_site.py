#!/usr/bin/env python3
import yaml
import argparse
import numpy as np
import spglib
from ase.io import vasp
from ase import Atoms

def load_supercell_data(filename="supercell.yaml") -> tuple:
    """
    Read supercell data from YAML file.
    
    Parameters:
    -----------
    filename: str
        Path to the YAML file containing supercell data.
    
    Returns:
    --------
    pstruc_file: str
        Path to the primitive structure file.
    P: np.ndarray
        Supercell matrix.
    """
    with open(filename, 'r') as f:
        data = yaml.safe_load(f)
        pstruc_file = data["primitive_structure_file"]
        P = np.array(data["supercell_matrix"])
    return pstruc_file, P

def find_equivalent_site_spglib(site, symprec=1e-5) -> None:
    """
    Find equivalent sites using spglib.
    
    Parameters:
    -----------
    site: np.ndarray
        Direct coordinates of the site in supercell.
    symprec: float 
        Symmetry precision for spglib.
    
    Returns:
    -------
    None
    """
    pstruc_file, P = load_supercell_data()
    primitive_cell = vasp.read_vasp(pstruc_file)
    
    # Convert site from supercell to primitive cell coordinates.
    transformed_site = np.mod(site@P, 1.0)
    
    # Prepare cell data for spglib.
    cell = (primitive_cell.get_cell(), 
            primitive_cell.get_scaled_positions(), 
            primitive_cell.get_atomic_numbers())

    dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
    if dataset is None:
        print("Symmetry search failed. Check symprec or structure.")
        return

    rotations = dataset['rotations']
    translations = dataset['translations']
    
    # Calculate equivalent sites.
    equiv_sites = []
    for R, t in zip(rotations, translations):
        # x' = R * x + t
        new_site = R @ transformed_site + t
        new_site = np.mod(new_site + 1e-10, 1.0) # Add small offset to avoid numerical issues.
        
        # Avoid duplicates.
        if not any(np.allclose(new_site, s, atol=symprec) for s in equiv_sites):
            equiv_sites.append(new_site)
    
    equiv_sites = np.array(equiv_sites)
    
    print(f"Space Group identified: {dataset['international']} ({dataset['number']})")
    print(f"Discovered {len(equiv_sites)} equivalent sites in the cell.")

    # Save results.
    equal_sites_atoms = Atoms(['H'] * len(equiv_sites), 
                              scaled_positions=equiv_sites, 
                              cell=primitive_cell.cell, pbc=True)
    
    marked_primitive = primitive_cell + equal_sites_atoms
    vasp.write_vasp('primitive_with_equal_sites.vasp', marked_primitive, direct=True, wrap=True)
    print("Saved marked primitive cell with equivalent sites to 'primitive_with_equal_sites.vasp'.")

def main():
    parser = argparse.ArgumentParser(description='Find equivalent sites using spglib.')
    parser.add_argument('-s', "--site", type=float, nargs=3, required=True,
                        help='Direct coordinates in SUPERCELL (3 values).')
    parser.add_argument('-p', "--prec", type=float, default=1e-5,
                        help='Symmetry precision (default: 1e-5).')
    args = parser.parse_args()
    
    site = np.array(args.site, dtype=float)
    find_equivalent_site_spglib(site, symprec=args.prec)

if __name__ == "__main__":
    main()