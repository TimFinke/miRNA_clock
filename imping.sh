#!/bin/bash
#SBATCH --job-name=imp_RF
#SBATCH -t 48:00:00
#SBATCH --ntasks=8
#SBATCH --output=imp_RF_23_11_25.out
#SBATCH --error=imp_RF_23_11_25.err
#SBATCH --mem=40GB
#SBATCH --mail-user=t.finke@erasmusmc.nl
#SBATCH --mail-type=BEGIN,END,FAIL
# #SBATCH --cpus-per-task=8

Rscript Imputing.R
wait

exit 0