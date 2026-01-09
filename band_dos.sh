#!/bin/bash
#-----------------------------------------------
# Use vaspkit to generate processed data of dos.
#-----------------------------------------------
# Check if there are input from command line
if [ $# -eq 0 ]; then
    echo "Usage: $0 element1 element2 ..."
    echo "Example: $0 Si O H"
    exit 1
fi

ELEMENTS=( "$@" )
ORBITALS=('s' 'py pz px' 'dxy dyz dz2 dxz dx2-y2')

for E in "${ELEMENTS[@]}"
do
    for O in "${ORBITALS[@]}"; do
        echo -e "115\n$E\n$O\n" | vaspkit > /dev/null
        if [ -f "PDOS_USER.dat" ]; then
            O_clean=${O// /_}
            mv PDOS_USER.dat "${E}_${O_clean}.dat"
            echo "${E}_${O_clean}.dat is generated."
        fi
    done 
done

echo 111 | vaspkit > /dev/null
echo TDOS.dat\&ITDOS.dat is generated.