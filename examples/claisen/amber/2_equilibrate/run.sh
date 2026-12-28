#!/bin/bash
cd "$(dirname "$0")" && source ../settings.sh
set -e
fast -i min.in   -p ../sys.parm7 -c ../sys.rst7 -ref ../sys.rst7 -o min.out   -r min.rst7
fast -i heat.in  -p ../sys.parm7 -c min.rst7    -ref min.rst7    -o heat.out  -r heat.rst7
fast -i press.in -p ../sys.parm7 -c heat.rst7   -ref heat.rst7   -o press.out -r press.rst7
cp press.rst7 ../start.rst7
