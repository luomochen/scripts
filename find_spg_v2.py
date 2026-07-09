#!/usr/bin/env python3
#------------------------------------------------------------
# This script identifies space groups and symmetry operations。
# using ASE and Spglib, with improved argument parsing and YAML output.
#------------------------------------------------------------
import os
import re
import argparse
import sys
import yaml
import numpy as np
import spglib
from ase.io import read

# Define precision levels.
PRECS = {
    "Hyperfine": 0.00001, 
    "Superfine": 0.0001, 
    "Ultrafine": 0.001, 
    "Fine": 0.01, 
    "Medium": 0.1, 
    "Coarse": 0.2, 
    "Ultracoarse": 0.5
}

def get_args() -> argparse.Namespace:
    """
    Argument parser for the script.
    -f/--file: Specify structure files manually.
    -s/--search: Automatically search for VASP files in current directory.
    -a/--accuracy: Set symmetry precision (default: Hyperfine).
    
    Parameters:
    -----------
    None
    
    Returns:
    --------
    argparse.Namespace
        Parsed command-line arguments.
    """
    parser = argparse.ArgumentParser(
        description="Identify space groups and symmetry operations using ASE and Spglib."
    )

    # Add mutually exclusive group for file input.
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        '-s', '--search', 
        action='store_true', 
        help='Automatically search for POSCAR, CONTCAR, or .vasp files in current directory.'
    )
    group.add_argument(
        '-f', '--file', 
        nargs='+', 
        help='Specify one or more structure files manually.'
    )

    # Add accuracy argument.
    parser.add_argument(
        '-a', '--accuracy', 
        default='Ultrafine',
        help=f'Symmetry precision. Can be a key {list(PRECS.keys())} or a float value (e.g. 1e-5).'
    )

    return parser.parse_args()

def parse_precision(acc_input) -> float:
    """
    Analyze and return the symmetry precision value.
    
    Parameters:
    -----------
    acc_input : str
        User input for accuracy, either a predefined key or a float value.
    
    Returns:
    --------
    float
        Symmetry precision value.
    """
    # Try to match predefined keys.
    for key, val in PRECS.items():
        if key.lower() == acc_input.lower():
            return val
    
    # Try to convert to float.
    try:
        val = float(acc_input)
        if val <= 0:
            raise ValueError("Precision must be positive.")
        return val
    except ValueError:
        print(f"Error: Invalid accuracy '{acc_input}'.")
        print(f"Please use a float or one of: {list(PRECS.keys())}")
        sys.exit(1)

def find_vasp_type_files():
    """查找当前目录下的 VASP 结构文件"""
    prob_files = []
    files = os.listdir()
    for file in files:
        if re.search(r"POSCAR", file) or re.search(r"CONTCAR", file) or re.search(r"\.vasp$", file):
            prob_files.append(file)
    return prob_files

def get_spglib_dataset(atoms, symprec):
    """ASE atoms -> spglib dataset"""
    cell = (atoms.get_cell(), atoms.get_scaled_positions(), atoms.get_atomic_numbers())
    dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
    return dataset

def analyze_files(files, symprec):
    """处理文件列表并返回结果字典"""
    results = {}
    
    print(f"Running with symmetry precision: {symprec}")
    print("-" * 50)

    for file in files:
        print(f"Processing: {file}...", end=" ")
        try:
            atoms = read(file)
            dataset = get_spglib_dataset(atoms, symprec)
            
            if dataset:
                sg_symbol = dataset['international']
                sg_number = int(dataset['number']) # Convert numpy int to standard int for YAML
                hall_symbol = dataset['hall']
                
                print(f"-> {sg_symbol} ({sg_number})")

                # 处理对称操作以便 YAML 输出 (numpy array -> list)
                operations = []
                rotations = dataset['rotations']
                translations = dataset['translations']
                
                for r, t in zip(rotations, translations):
                    operations.append({
                        'rotation': r.tolist(),
                        'translation': t.tolist()
                    })

                results[file] = {
                    'status': 'success',
                    'space_group': sg_symbol,
                    'number': sg_number,
                    'hall_symbol': hall_symbol,
                    'num_operations': len(operations),
                    'symmetry_operations': operations
                }
            else:
                print("-> Failed (No symmetry found)")
                results[file] = {'status': 'failed', 'reason': 'No symmetry found'}

        except Exception as e:
            print(f"-> Error: {str(e)}")
            results[file] = {'status': 'error', 'reason': str(e)}
            
    return results

def save_yaml(data, output_file="symmetry_analysis.yaml"):
    """保存结果到YAML文件"""
    try:
        with open(output_file, 'w', encoding='utf-8') as f:
            # sort_keys=False 保持写入顺序
            yaml.dump(data, f, default_flow_style=None, sort_keys=False, allow_unicode=True)
        print("-" * 50)
        print(f"Results saved to: {os.path.abspath(output_file)}")
    except IOError as e:
        print(f"Error saving YAML file: {e}")

def main():
    args = get_args()
    
    # 1. 确定精度
    symprec = parse_precision(args.accuracy)

    # 2. 确定文件列表
    files_to_process = []
    if args.search:
        files_to_process = find_vasp_type_files()
        if not files_to_process:
            print("No VASP files (POSCAR/CONTCAR/.vasp) found in current directory.")
            sys.exit(0)
    else:
        # 过滤掉不存在的文件
        for f in args.file:
            if os.path.exists(f):
                files_to_process.append(f)
            else:
                print(f"Warning: File '{f}' does not exist, skipping.")
        if not files_to_process:
            print("No valid files to process.")
            sys.exit(0)

    # 3. 分析并获取数据
    analysis_data = analyze_files(files_to_process, symprec)

    # 4. 保存为YAML
    if analysis_data:
        save_yaml(analysis_data)

if __name__ == "__main__":
    main()