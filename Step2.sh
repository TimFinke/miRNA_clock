#!/bin/bash
#SBATCH --job-name=step2
#SBATCH -t 48:00:00
# #SBATCH --ntasks=8
#SBATCH --output=step2.out
#SBATCH --error=step2.err
#SBATCH --mem=50GB
#SBATCH --mail-user=t.finke@erasmusmc.nl
#SBATCH --mail-type=BEGIN,END,FAIL
# #SBATCH --cpus-per-task=8

Rscript Step2.R
wait

exit 0