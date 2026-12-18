#!/bin/bash
#SBATCH -p odap
#SBATCH --job-name=f05_beta
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=fixes/logs/f05_beta_%j.log
export LD_LIBRARY_PATH=/share/apps/compilers/gcc/10.5.0/lib64:/share/apps/compilers/gcc/10.5.0/lib:/share/apps/common/R/4.5.1/lib:$LD_LIBRARY_PATH
export R_LIBS=$PWD/.tmp/Rlib R_PROFILE_USER=/dev/null
/share/apps/common/R/4.5.1/bin/Rscript fixes/f05_beta.R
