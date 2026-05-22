#!/bin/bash
#SBATCH --job-name=step1
#SBATCH -t 48:00:00
# #SBATCH --ntasks=8
#SBATCH --output=step1.out
#SBATCH --error=step1.err
#SBATCH --mem=70GB
#SBATCH --mail-user=t.finke@erasmusmc.nl
#SBATCH --mail-type=BEGIN,END,FAIL
# #SBATCH --cpus-per-task=8

Rscript Step1.R
wait

exit 0