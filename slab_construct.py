#!/usr/bin/env python
# -*- coding: UTF-8 -*-
#-----------------------------------------------
# Constructing Coherent Interfaces Using Pymatgen
#-----------------------------------------------
from pymatgen.analysis.interfaces.coherent_interfaces import CoherentInterfaceBuilder
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.core.structure import Structure

substratrate_Si = Structure.from_file("./Si_conventional.cif")
film_Li = Structure.from_file("./Li_convention.cif")

# 实例化
cib = CoherentInterfaceBuilder(
    substrate_structure=substratrate_Si,
    film_structure=film_Li,
    film_miller=([1,0,0]),
    substrate_miller=([1,0,0]),
    zslgen=ZSLGenerator(),
)

# 生成表面
interfaces = cib.get_interfaces(
    termination=cib.terminations[0],  # 上下层结构暴露面
    gap=2.0,        # 异质结间距
    vacuum_over_film=20.0,     # 真空层厚度
    film_thickness=2,      # 表层结构厚度
    substrate_thickness=4,     # 基底结构厚度
    in_layers=True      
)

count = 0
for i, interface in enumerate(interfaces):
    print(f"Interface {i}:")
    print(interface)
    count += 1
print(f"Total number of interfaces: {count}")

def main():
    pass

if __name__ == "__main__":
    main()