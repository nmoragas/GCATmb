#!/bin/bash
#SBATCH -J gcat_dmm
#SBATCH -p odap
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o audit/out/05_dmm_%j.log
# module unavailable in broker jobs: call R 4.5.1 by absolute path
cd /home/h501uvma/prj/GCATmb
/share/apps/common/R/4.5.1/bin/Rscript audit/05_dmm.R
