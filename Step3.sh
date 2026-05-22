#!/bin/bash
#SBATCH --job-name=step3
#SBATCH -t 48:00:00
# #SBATCH --ntasks=8
#SBATCH --output=step3.out
#SBATCH --error=step3.err
#SBATCH --mem=50GB
#SBATCH --mail-user=t.finke@erasmusmc.nl
#SBATCH --mail-type=BEGIN,END,FAIL
# #SBATCH --cpus-per-task=8

Rscript Step3.SLURM.R
wait

exit 0