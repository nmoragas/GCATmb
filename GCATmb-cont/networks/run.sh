#!/bin/sh
# Run a networks/ script with the project R setup (gcc 10.5 runtime for Rcpp packages).
export LD_LIBRARY_PATH=/share/apps/compilers/gcc/10.5.0/lib64:$LD_LIBRARY_PATH
R_LIBS=.tmp/Rlib R_PROFILE_USER=/dev/null /share/apps/common/R/4.5.1/bin/Rscript "$@"
