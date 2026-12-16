export_shapes <- function(){
 path <- file.path(cp,"shape")
 key <- list(main=integrity,code=tools::md5sum("R/07_shape.R"))
 stopifnot(identical(readRDS(file.path(path,"run.rds")),key))
 paths <- file.path(path,sprintf("shape_%04d.rds",0:B))
 stopifnot(all(file.exists(paths)),length(paths)==1001L)
 obj <- lapply(paths,readRDS)
 status <- data.table(draw=0:B,status=vapply(obj,"[[","","status"),warning=vapply(obj,"[[","","warnings"),
     gradient=vapply(obj,function(x)if(is.null(x$gradient)) NA_real_ else x$gradient,0.0))
 writeout(status,"shape_status")
 use <- status[status=="ok",draw]
 stopifnot(0L%in%use,length(use)-1L>=.95*B,obj[[1L]]$grid_error<1e-8)
 calc <- function(v) {
    est <- v[1L,]; q <- apply(v[-1,,drop=FALSE],2,verified_percentile,p=c(.025,.975))
    stopifnot(all(is.finite(c(est,q))))
    data.table(est=est,lo=q[1,],hi=q[2,],se=apply(v[-1,,drop=FALSE],2,sd),success=nrow(v)-1)
 }
 z <- do.call(rbind,lapply(obj[use+1L],"[[","estimate"))
 stopifnot(max(abs(z[,"total"]-z[,"school_late"]-z[,"resid_late"]))<1e-8,
           max(abs(z[,"total"]-z[,"school_early"]-z[,"resid_early"]))<1e-8)
 comp <- cbind(data.table(term=colnames(z)),calc(z))
 writeout(comp,"shape_components")
 d <- do.call(rbind,lapply(obj[use+1L],"[[","accuracy"))
 k <- data.table(dec=rep(c(1950L,1990L),each=9),quantity=rep(c("fitted","observed","difference"),each=3,times=2),
                 age_mark=rep(c(15,18,20),6))
 acc <- cbind(k,calc(d))
 sc <- fread(file.path(out,"milestone_fit.csv"))[zone=="Nigeria"]
 oa <- merge(sc,acc[quantity=="observed"],by=c("dec","age_mark"))
 stopifnot(nrow(oa)==6L,max(abs(oa$observed-oa$est))<1e-8)
 writeout(acc,"shape_fit")
 base <- fread(file.path(out,"joint_completion.csv"))
 both <- intersect(use,c(0L,base[all_ok==TRUE,draw]))
 stopifnot(length(both)-1L>=.95*B)
 full <- lapply(file.path(cp,sprintf("draw_%04d.rds",both)),readRDS)
 orig <- do.call(rbind,lapply(full,function(x)x$school$est[,colnames(z),drop=FALSE]))
 writeout(cbind(data.table(term=colnames(z)),calc(z[match(both,use),,drop=FALSE]-orig)),"shape_minus_original")
 writeout(data.table(attempts=B,success=length(use)-1L,failed=B-length(use)+1L,paired=length(both)-1L,
        warnings=status[draw>0 & warning!="",.N],grid_max_error=obj[[1L]]$grid_error),"shape_checks")
 print(comp)
}
