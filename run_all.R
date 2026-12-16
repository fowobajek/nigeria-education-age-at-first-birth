# Run from this directory. DHS_DIR points to the directory containing survey year folders.
# A separate directory is used for all products of the revision.
options(warn=1,stringsAsFactors=FALSE, digits=15, width=120)
Sys.setenv(OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
source("R/00_intervals.R")
source("R/01_data.R")
source("R/02_models.R")
if(!nzchar(Sys.getenv("DHS_DIR"))) stop("Set DHS_DIR to the secured directory holding the six year subdirectories.")
dhs <- normalizePath(Sys.getenv("DHS_DIR"),mustWork=TRUE)
expected <- fread("input_checksums.csv")
B <- 1000L; seed <- 20261020L
workers <- max(1L,as.integer(Sys.getenv("CORES","2")))
if(.Platform$OS.type=="windows") workers <- 1L
mode <- Sys.getenv("STAGE","all")
stopifnot(mode %in% c("all","models","describe","shape","final"))
out <- Sys.getenv("JBS_OUT","output")
cp <- file.path(out,"checkpoints")
dir.create(cp,recursive=TRUE,showWarnings=FALSE)
writeout <- function(x,n) fwrite(x,file.path(out,paste0(n,".csv")),na="NA")
say <- function(...) {cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"...",...,"\n");flush(stdout())}
say("Read and verify all twelve recode files")
zz <- build(); women <- zz$x; D <- zz$d; frame <- zz$frame; rm(zz)
M <- multipliers(frame,B,seed)
say("All input and frame checks passed.",nrow(women),"women.",nrow(D),"in target cohorts.",nrow(M),"PSUs.")
knots <- setNames(lapply(specs,function(s) spline_def(D,s)),specs)
integrity <- list(sources=tools::md5sum(c("R/01_data.R","R/02_models.R","input_checksums.csv")),
                  version=R.version.string,pkgs=sapply(c("rstpm2","nnet","survival","haven","data.table"),function(p) as.character(packageVersion(p))),
                  seed=seed,B=B,knots=knots,draws=digest::digest(M,algo="sha256"))
tag <- file.path(cp,"run.rds")
if(file.exists(tag)) {stopifnot(identical(readRDS(tag),integrity))} else saveRDS(integrity,tag)
put <- function(obj,path) {
 tmp <- paste0(path,".",Sys.getpid(),".tmp"); saveRDS(obj,tmp)
 if(!file.rename(tmp,path)) stop("Unable to commit checkpoint")
}
if(mode %in% c("models","all")){
 say("Point estimates")
 runone <- function(b) {
  path <- file.path(cp,sprintf("draw_%04d.rds",b))
  if(file.exists(path)) {
    v <- readRDS(path)
    stopifnot(identical(names(v),specs))
  } else {
    m <- if(b==0L) rep(1,nrow(frame)) else M[,b]
    v <- setNames(lapply(specs,function(s) safe_fit(D,s,m,knots[[s]])),specs)
    put(v,path)
  }
  vapply(v,function(x)x$status,character(1))
 }
 point <- runone(0L);print(point);stopifnot(all(point=="ok"))
 say("Starting",B,"replicates with",workers,"workers")
 index <- seq_len(B)
 passed <- setNames(integer(length(specs)),specs)
 for(gg in split(index,ceiling(index/(workers*3)))){
   gc(FALSE)
   status <- parallel::mclapply(gg,runone,mc.cores=workers,mc.set.seed=FALSE,mc.preschedule=TRUE)
   stopifnot(!any(vapply(status,inherits,logical(1),"try-error")))
   passed <- passed+colSums(do.call(rbind,status)=="ok")
   say("Through",max(gg),":",paste(names(passed),passed,collapse=" / "))
 }
 say("Completed all attempts")
 stopifnot(min(passed)>=ceiling(.95*B))
}
if(mode %in% c("all","shape")){
 source("R/07_shape.R")
 shape_draws()
}
if(mode %in% c("all","final","describe")){
  source("R/03_describe.R")
  describe()
  source("R/03b_composition.R")
  composition()
  source("R/03c_aligned.R")
  aligned()
  source("R/05_validate.R")
  validate_descriptions()
  say("Design-based descriptions complete")
}
if(mode %in% c("all","final")){
 source("R/04_export.R")
 export_models()
 validate_points()
 source("R/06_diagnostics.R")
 diagnostics()
 interval_stability()
 source("R/08_shape_export.R")
 export_shapes()
 say("All model summaries complete")
 source("R/09_precision.R")
 say("Starting the post hoc precision check of direct comparisons")
 run_precision(list(x=women,frame=frame),out,check_main=TRUE)
}
say("Finished stage",mode)
if (mode %in% c("all","final") && Sys.getenv("PAPER_EXPORT","0")=="1") {
 say("Writing the paper tables and figures")
 Sys.setenv(JBS_OUT=normalizePath(out),PYTHONDONTWRITEBYTECODE="1")
 for (f in c("paper/tables.py","paper/figures.py")){
   rc <- system2(Sys.getenv("PYTHON_BIN","python3"),args=f)
   if(rc!=0L) stop(paste("Paper export failed for",f))
 }
 say("Display exports complete")
}
