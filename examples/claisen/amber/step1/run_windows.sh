#!/bin/bash
# bash run_windows.sh          all windows, one after the other
# bash run_windows.sh 0 5 9    only these; windows do not depend on each other
cd "$(dirname "$0")" && source ../settings.sh
for k in ${@:-$(seq 0 38)}; do
  w=$(printf "w%02d" $((10#$k)))
  grep -qs "Final Performance Info" $w/w.out && continue
  ( cd $w && sander -i w.in -p ../../sys.parm7 -c seed.rst7 -o w.out -r w.rst7 -x w.nc )
done
