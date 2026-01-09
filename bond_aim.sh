#!/bin/bash
#----------------------------------------
# Make QTAIM analysis easy with critic2.
#----------------------------------------
echo "Using units in Angstrom."
echo "Warning: The input arguments are treated as direct coordinates."

# Check if the correct number of arguments is provided.
if [ $# -ne 4 ]; then
    echo "Error: Need exactly 4 arguments: directly x y z coordinates and searching radius r."
    echo "Usage: x y z r"
    exit 1
fi

X="$1"
Y="$2"
Z="$3"
R="$4"

echo "critic2 starts working..."
echo "Direct: X=$X, Y=$Y, Z=$Z".
echo "Searching radius: $R Angstrom."

# Generate the Critic2 script.
cat > cps.cri <<EOF
UNITS ANGSTROM
CRYSTAL AECCAR0
LOAD AECCAR0
LOAD AECCAR2
LOAD AS "\$1+\$2" ID RHOAE
REFERENCE RHOAE
AUTO SEED SPHERE X0 $X $Y $Z RADIUS $R NPHI 10 NTHETA 14 NR 7 CLIP SPHERE $X $Y $Z $R
CPREPORT cps.POSCAR
CPREPORT bps.cif graph
CPREPORT cps.json
EOF

echo "Generated critic2 script (cps.cri): done."
echo "The output from critic2 will be saved in critic2.log."

# Run critic2 and show only the CP searching progress.
# stdbuf is used to make the output line-buffered, -o is for setting stdout, L is for line buffering.
# 2>&1 is to redirect stderr to stdout, so that both are captured by tee, and awk is used for capturing the relevant lines.
stdbuf -oL critic2 cps.cri 2>&1 | tee critic2.log | awk '/\+ Searching for CPs/{flag=1} /\+ Sorting the CPs/{print; flag=0} flag'

# Check output files.
if [[ -f cps.POSCAR && -f cps.json && -f bps.cif ]]; then
    mv -f cps.POSCAR cps.vasp
    echo -e "Output file was saved as cps.vasp, cps.json, bps.cif."
else
    echo -e "Error: output files not found, critic2 may have failed."
    exit 2
fi

#MESHTYPE FRANCHINI VERYGOOD
#AUTO SEED MESH
#Todo: Add NCI analysis option.