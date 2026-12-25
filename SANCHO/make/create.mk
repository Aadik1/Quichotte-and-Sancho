# make/create.mk -- KCL CREATE HPC
# Load the modules first:  source hpc/create/modules.sh
#   (gcc/12.5.0, openblas/0.3.33 as of Nov 2026; check: module spider openblas)
# The spack module puts OpenBLAS on LIBRARY_PATH, so no -L is needed here. It does NOT
# set LD_LIBRARY_PATH: modules.sh adds the openblas lib folder for run time.
# The spack libraries are built per CPU type (login node: Intel cascadelake; cpu
# partition: AMD zen2/zen3/zen5). A binary built on the login node dies on the compute
# nodes with "Illegal instruction": hpc/create/job.slurm builds on the node it runs on.
FC         = gfortran
FFLAGS     = -O2 -fopenmp
DEBUGFLAGS = -O0 -g -fopenmp -fcheck=all -ffpe-trap=invalid,zero,overflow -fbacktrace -Wall
MODFLAG    = -J
INCLUDES   =
LIBS       = -lopenblas
