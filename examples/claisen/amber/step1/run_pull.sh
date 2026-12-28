#!/bin/bash
# Put the model of the transition state into the water, let the water settle, then pull from there to both ends:
# like this the shape of the molecule in the transition state (chair or boat, endo or exo) is the one that was chosen.
cd "$(dirname "$0")" && source ../settings.sh
set -e
python3 middle.py ../start.rst7
sander -i water_min.in -p ../sys.parm7 -c middle.rst7 -o water_min.out -r water_min.rst7
sander -i water_md.in -p ../sys.parm7 -c water_min.rst7 -o water_md.out -r water_md.rst7
sander -i near.in -p ../sys.parm7 -c water_md.rst7 -o near.out -r near.rst7 -x near.nc
sander -i back.in -p ../sys.parm7 -c near.rst7 -o back.out -r back.rst7 -x back.nc
sander -i pull.in -p ../sys.parm7 -c near.rst7 -o pull.out -r pull.rst7 -x pull.nc
python3 seeds.py
