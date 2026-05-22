#!/bin/bash
#SBATCH --job-name=step2_prep
#SBATCH -t 48:00:00
# #SBATCH --ntasks=8
#SBATCH --output=step2_prep.out
#SBATCH --error=step2_prep.err
#SBATCH --mem=50GB
#SBATCH --mail-user=t.finke@erasmusmc.nl
#SBATCH --mail-type=BEGIN,END,FAIL
# #SBATCH --cpus-per-task=8

Rscript Step2_prep.R
wait

exit 0