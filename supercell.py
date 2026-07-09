#!/usr/bin/env python3
#--------------------------------------------------------------
# A script for creating supercells with enhanced functionality.
#--------------------------------------------------------------
import yaml
import argparse
import numpy as np
import spglib
from ase.io import vasp
from ase import Atoms
from ase import Atoms
from ase.io import read, write
from ase.build import make_supercell, find_optimal_cell_shape

def sort_atoms(atoms: Atoms, order_list: list) -> Atoms:
    """
    Sort atoms in ASE Atoms object according to specified element order.
    
    Parameters:
    -----------
    atoms: Atoms
        ASE Atoms object to be sorted.
    order_list: list
        List of element symbols defining the desired order.
    
    Returns:
    --------
        Atoms: Sorted ASE Atoms object.
    """
    symbols = atoms.get_chemical_symbols()
    positions = atoms.get_positions()
    cell = atoms.cell
    pbc = atoms.pbc

    sorted_indices = []
    for element in order_list:
        sorted_indices.extend([i for i, s in enumerate(symbols) if s == element])

    sorted_atoms = Atoms(
        [symbols[i] for i in sorted_indices],
        positions=[positions[i] for i in sorted_indices],
        cell=cell,
        pbc=pbc
    )
    return sorted_atoms

def save_supercell_data(pstruc_file, multiple, element_order, expand_type, P):
    """
    Save supercell data to YAML file with metadata.
    
    Parameters:
    -----------
    pstruc_file: str
        Path to the primitive structure file.
    multiple: int
        Expansion factor for the supercell.
    element_order: list
        List of element symbols defining the order.
    expand_type: str
        Type of expansion ('sc' or 'fcc').
    P: np.ndarray
        Supercell matrix.
    
    Returns:
    --------
        None
    """
    data = {
        "primitive_structure_file": pstruc_file,
        "expand_times": multiple,
        "element_order": element_order,
        "supercell_shape": expand_type,
        "supercell_matrix": P.tolist(),
        "transposed_matrix": P.T.tolist(),
        "note": "Matrix format: ASE uses P matrix, Phonopy/VESTA use P.T"
    }

    with open("supercell.yaml", 'w') as f:
        yaml.dump(data, f, sort_keys=False, default_flow_style=False)

def load_supercell_data(filename="supercell.yaml") -> tuple:
    """
    Load supercell data from YAML file.
    
    Parameters:
    -----------
    filename: str
        The path to read the YAML file from.
    
    Returns:
        pstruc_file: str, path to primitive structure file
        multiple: int, expansion factor
        element_order: list, order of elements
        expand_type: str, type of expansion
        P: np.ndarray, supercell matrix
    """
    with open(filename, 'r') as f:
        data = yaml.safe_load(f)
        pstruc_file = data["primitive_structure_file"]
        multiple = data["expand_times"]
        element_order = data["element_order"]
        expand_type = data["supercell_shape"]
        P = np.array(data["supercell_matrix"])
    return pstruc_file, multiple, element_order, expand_type, P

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
    pstruc_file, _, _, _, P = load_supercell_data()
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

def process_supercell(pstruc_file, sstruc_file, multiple, element_order, expand_type, parameter_read):
    """
    Main processing pipeline for supercell creation.
    
    Parameters:
    -----------
    pstruc_file: str
        Path to the primitive structure file.
    sstruc_file: str
        Path to save the supercell.
    multiple: int
        Expansion factor for the supercell.
    element_order: list
        List of element symbols defining the order.
    expand_type: str
        Type of expansion ('sc' or 'fcc').
    parameter_read: bool
        Whether to read parameters from YAML file.
    
    Returns:
    --------
        None
    """
    if parameter_read:
        try:
            pstruc_file, multiple, element_order, expand_type, P = load_supercell_data("supercell.yaml")
            primitive = read(pstruc_file)
        except FileNotFoundError:
            print("Cannot find the supercell.yaml file.")
            return
    else:
        print("Generating new optimal supercell matrix")
        primitive = read(pstruc_file)

        if expand_type not in ["sc", "fcc"]:
            raise ValueError("expand_type must be 'sc' or 'fcc'.")

        P = find_optimal_cell_shape(primitive.cell, multiple, expand_type)

        # If no element_order is provided, use the default chemical order
        if element_order is None:
            element_order = list(dict.fromkeys(primitive.get_chemical_symbols()))
        
        save_supercell_data(pstruc_file, multiple, element_order, expand_type, P)

    final_supercell = make_supercell(primitive, P, expand_type)
    sorted_supercell = sort_atoms(final_supercell, element_order)
    write(sstruc_file, sorted_supercell, format='vasp', direct=True)

def main():
    parser = argparse.ArgumentParser(description="Run making supercell using YAML input.")
    parser.add_argument("-c", "--create",
                        action='store_true', help="Create supercell from YAML file.")
    parser.add_argument("-r", "--read",
                        action='store_true',
                        help="Read cell expansion parameters from YAML file.")
    parser.add_argument("-p", "--primitive", 
                        type=str, default="primitive_cell.vasp", 
                        help="Path to primitive cell you need to expand.")
    parser.add_argument("-s", "--supercell",
                        type=str, default="supercell.vasp",
                        help="Path to save the supercell.")
    parser.add_argument("-m", "--multiple",
                        type=int, default=1,
                        help="The times of cell expand.")
    parser.add_argument("-o", "--order", 
                        type=str, nargs='+', default=None,
                        help="Designate the order of elements in the supercell.")
    parser.add_argument("-e", "--expand_type",
                        default="sc", type=str,
                        help="The way to expand supercell, sc or fcc.")
    parser.add_argument("--site", type=float, nargs=3, default=None, 
                        help='Direct coordinates in SUPERCELL (3 values).')
    parser.add_argument("--prec", type=float, default=1e-5,
                        help='Symmetry precision (default: 1e-5).')
    args = parser.parse_args()

    if args.create:
        process_supercell(
            pstruc_file=args.primitive,
            sstruc_file=args.supercell,
            multiple=args.multiple,
            element_order=args.order,
            expand_type=args.expand_type,
            parameter_read=args.read
        )
    if args.site is not None:
        site = np.array(args.site, dtype=float)
        find_equivalent_site_spglib(site, symprec=args.prec)

if __name__ == "__main__":
    main()