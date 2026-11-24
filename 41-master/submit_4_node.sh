#!/bin/sh
#SBATCH -N 4
#SBATCH --qos=small
#SBATCH --ntasks-per-node=48
#SBATCH --time=23:00:00
#SBATCH --job-name=D3Q41
#SBATCH --error=job.%J.err_node
#SBATCH --output=job.%J.out_node
#SBATCH --partition=standard
cd $SLURM_SUBMIT_DIR
mkdir outputs
module load compiler/openMPI/3.1.0/gcc/7.3.0
MACHINE_FILE=nodes.$SLURM_JOBID
scontrol show hostname $SLURM_JOB_NODELIST > $MACHINE_FILE
OUTPUTNAME=output.$SLURM_JOBID.dat
mpirun -machinefile $MACHINE_FILE -np 180 ./reTau.out > ./outputs/$OUTPUTNAME
module unload compiler/openMPI/3.1.0/gcc/7.3.0

