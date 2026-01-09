#!/usr/bin/env python3
#------------------------------------------
# Calculate DIPOL center (fractional) for a VASP slab,
# excluding fixed atoms (Selective dynamics)
#------------------------------------------
import argparse
from ase.io import read
from ase.constraints import FixAtoms, FixCartesian

def read_structure(file_name):
    """Read POSCAR/CONTCAR into ASE Atoms."""
    atoms = read(file_name)
    return atoms

def get_mobile_indices(atoms):
    """
    Return indices of atoms that are NOT fixed.
    Works with Selective Dynamics, FixAtoms, FixCartesian.
    """
    # default assumption: all atoms are mobile
    mobile = [True] * len(atoms)

    for c in atoms.constraints:

        # Case 1: Entire atoms fixed
        if isinstance(c, FixAtoms):
            for idx in c.index:
                mobile[idx] = False

        # Case 2: Some directions fixed (FixCartesian)
        elif isinstance(c, FixCartesian):
            for idx, mask in zip(c.index, c.mask):
                # If any Cartesian component is fixed, treat the atom as fixed
                if any(mask):
                    mobile[idx] = False

    return [i for i, ismob in enumerate(mobile) if ismob]

def calc_dipol_fractional(atoms, indices):
    """Compute DIPOL center using fractional coordinates of selected atoms."""
    pos_frac = atoms.get_scaled_positions()
    dipol = pos_frac[indices].mean(axis=0)
    return dipol

def main():
    parser = argparse.ArgumentParser(
        description="Calculate DIPOL center (fractional), excluding fixed atoms."
    )
    parser.add_argument("stru_file", type=str,
                        help="POSCAR / CONTCAR / any ASE-readable structure.")
    args = parser.parse_args()

    atoms = read_structure(args.stru_file)
    mobile_idx = get_mobile_indices(atoms)

    print(f"Total atoms: {len(atoms)}")
    print(f"Mobile atoms: {len(mobile_idx)}\n")

    dipol = calc_dipol_fractional(atoms, mobile_idx)

    print("DIPOL (fractional):", dipol)
    print("\nINCAR line:")
    print(f"DIPOL = {dipol[0]:.6f} {dipol[1]:.6f} {dipol[2]:.6f}")

if __name__ == "__main__":
    main()