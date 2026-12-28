#!/bin/bash
# Topology: GAFF2 with AM1-BCC charges, TIP3P water, neutral box
cd "$(dirname "$0")" && source ../settings.sh
set -e
antechamber -i M01.pdb -fi pdb -o M01.mol2 -fo mol2 -c bcc -nc 0 -at gaff2 -rn M01 -pf y -s 0
parmchk2 -i M01.mol2 -f mol2 -o M01.frcmod -s gaff2
tleap -f leap.in > leap.log
ls -l ../sys.parm7 ../sys.rst7
python3 check.py
