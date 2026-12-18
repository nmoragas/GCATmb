#!/bin/bash
#SBATCH -J gcat_10_clusterability
#SBATCH -p odap
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 24:00:00
#SBATCH -o audit/out/10_clusterability_%j.log
# module unavailable in broker jobs: call R 4.5.1 by absolute path;
# project .tmp library for sigclust/M3C; skip ~/.Rprofile (it resets .libPaths)
cd /home/h501uvma/prj/GCATmb
# gcc 10.5 runtime (normally set by module load) needed by Rcpp
export LD_LIBRARY_PATH=/share/apps/compilers/gcc/10.5.0/lib64:/share/apps/compilers/gcc/10.5.0/lib:/share/apps/common/R/4.5.1/lib:$LD_LIBRARY_PATH
export R_LIBS=/home/h501uvma/prj/GCATmb/.tmp/Rlib R_PROFILE_USER=/dev/null
/share/apps/common/R/4.5.1/bin/Rscript audit/10_clusterability.R
