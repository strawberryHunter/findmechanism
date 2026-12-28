# How to run Amber on this computer. Change these lines if the programs are elsewhere.
: "${CORES:=${SLURM_NTASKS:-4}}"
[ -n "$AMBERHOME" ] && [ -f "$AMBERHOME/amber.sh" ] && source "$AMBERHOME/amber.sh"
sander() { mpirun -np "$CORES" sander.MPI -O "$@"; }          # sander.MPI with DFTB3
fast() { mpirun -np "$CORES" pmemd.MPI -O "$@"; }             # classical steps; `pmemd.cuda -O "$@"` is faster
