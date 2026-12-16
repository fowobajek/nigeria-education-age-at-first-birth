# Run from the repository root with DHS_DIR set to the secured year folders.
# A standalone rerun of the original direct comparisons, pilot and precision check.
# No saved model checkpoints or pre-computed survey results are needed.
options(warn=1,stringsAsFactors=FALSE,digits=15)
Sys.setenv(OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
if(!nzchar(Sys.getenv("DHS_DIR")))stop("Set DHS_DIR to the secured directory holding the six year subdirectories.")
source("R/00_intervals.R")
source("R/01_data.R")
source("R/09_precision.R")
dhs <- normalizePath(Sys.getenv("DHS_DIR"),mustWork=TRUE)
expected <- fread("input_checksums.csv")
root <- Sys.getenv("JBS_OUT","output")
if(!nzchar(root))stop("Provide a non-empty JBS_OUT or unset the variable.")
run_precision(build(),root)
