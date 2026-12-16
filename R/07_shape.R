# Cohort-specific age shapes. Post hoc diagnostic motivated by the age-18 discrepancy.
shape_fit <- function(b,check_grid=FALSE){
 u <- if(b==0L) rep(1,nrow(D)) else M[D$idx,b]
 d <- D[u>0,,drop=FALSE]
 d$w <- d$wt*u[u>0];d$w <- d$w/mean(d$w)
 d$M <- factor(d$sec)
 k <- knots$school
 sm <- as.formula(substitute(~nsx(log(time),knots=K,Boundary.knots=B)+A:nsx(log(time),knots=K,Boundary.knots=B),
                 list(K=k[2:4],B=range(k))))
 fit <- stpm2(Surv(time,event)~A*M+zone+religion+urban+factor(year),data=d,weights=w,smooth.formula=sm)
 sc <- multinom(M~A+zone+religion+urban+factor(year),data=d,weights=w,trace=FALSE,maxit=500L)
 if(!isTRUE(fit@details$convergence==0L) || sc$convergence!=0L ||
    any(!is.finite(c(coef(fit),coef(sc))))) stop("Shape fit failed")
 prof <- as.data.frame(as.data.table(d)[,.(mass=sum(w)),by=.(zone,religion,urban,year)])
 h <- seq(.25,20,by=.25); g <- nrow(prof)
 pieces <- lapply(0:1,function(a){
   prof$A <- a
   p <- as.numeric(predict(sc,newdata=prof,type="probs"))
   if(any(!is.finite(p)) || any(p<0 | p>1)) stop("Schooling predictions failed")
   # Hazards are proportional only WITHIN cohort. Build one curve per cohort.
   ref <- prof[rep(1,80),];ref$M <- factor(0,levels=0:1);ref$time <- h
   H <- as.numeric(predict(fit,newdata=ref,type="cumhaz"))
   if(any(!is.finite(H)) || any(H<=0) || min(diff(H)) < -1e-8) stop("Invalid cohort curve")
   nd <- prof[rep(seq_len(g),times=2),]
   nd$time <- 10
   nd$M <- factor(rep(0:1,each=g))
   bases <- as.numeric(predict(fit,newdata=nd,type="cumhaz"))
   S <- exp(-outer(bases,H/H[40L]))
   if(any(!is.finite(S)) || any(S>1 | S<0)) stop("Invalid survival probability")
   gap <- NA_real_
   if(check_grid){
     large <- nd[rep(seq_len(2*g),each=80),]
     large$time <- rep(h,2*g)
     cmp <- matrix(as.numeric(predict(fit,newdata=large,type="surv")),nrow=2*g,byrow=TRUE)
     gap <- max(abs(cmp-S))
     if(gap>1e-8) stop("Full-grid discrepancy")
   }
   mu <- matrix(10+.25*(.5+rowSums(S)-.5*S[,80L]),ncol=2)
   # Check fitted and observed percentages on each woman's actual profile.
   zz <- d[d$age>=20 & d$A==a,]
   ii <- match(paste(zz$zone,zz$religion,zz$urban,zz$year),
               paste(prof$zone,prof$religion,prof$urban,prof$year))+g*zz$sec
   ff <- 100*(1-S[ii,c(20,32,40),drop=FALSE])
   ob <- 100*cbind(zz$event==1 & zz$time<=5,zz$event==1 & zz$time<=8,zz$event==1 & zz$time<=10)
   f <- colSums(ff*zz$w)/sum(zz$w);o <- colSums(ob*zz$w)/sum(zz$w)
   list(p=p,mu=mu,accuracy=c(f,o,f-o),grid_error=gap)
 })
 one <- function(i,j) {
   a <- pieces[[i]]$mu; p <- pieces[[j]]$p
   weighted.mean(a[,1L]*(1-p)+a[,2L]*p,prof$mass)
 }
 ee <- one(1,1); el <- one(1,2); le <- one(2,1); ll <- one(2,2)
 val <- c(q00=ee,q01=el,q10=le,q11=ll,total=ll-ee,school_late=ll-le,resid_late=le-ee,
          school_early=el-ee,resid_early=ll-el,order_diff=ll-le-el+ee)
 ac <- c(pieces[[1]]$accuracy,pieces[[2]]$accuracy)
 if(any(!is.finite(c(val,ac)))) stop("Unusable prediction")
 list(status="ok",gradient=as.numeric(fit@details$maxgrad),n=nrow(d),estimate=val,accuracy=ac,
      grid_error=max(pieces[[1]]$grid_error,pieces[[2]]$grid_error))
}
shape_draws <- function(){
 path <- file.path(cp,"shape")
 dir.create(path,showWarnings=FALSE)
 key <- list(main=integrity,code=tools::md5sum("R/07_shape.R"))
 tag <- file.path(path,"run.rds")
 if(file.exists(tag)) stopifnot(identical(readRDS(tag),key)) else saveRDS(key,tag)
 run <- function(b){
  nm <- file.path(path,sprintf("shape_%04d.rds",b))
  if(file.exists(nm)) obj <- readRDS(nm) else {
   warnings <- character(0)
   obj <- tryCatch(withCallingHandlers(shape_fit(b,b==0L),warning=function(w){
    warnings <<- c(warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
   }),error=function(e)list(status=conditionMessage(e)))
   obj$warnings <- paste(unique(warnings),collapse=" | ")
   put(obj,nm)
  }
  as.character(obj$status)
 }
 say("Checking cohort-specific spline point fit")
 pt <- run(0L); if(pt!="ok") stop(pt)
 print(readRDS(file.path(path,"shape_0000.rds"))$estimate)
 passed <- 0L
 for(gg in split(seq_len(B),ceiling(seq_len(B)/(workers*5)))){
   gc(FALSE)
   z <- parallel::mclapply(gg,run,mc.cores=workers,mc.preschedule=TRUE,mc.set.seed=FALSE)
   stopifnot(!any(vapply(z,inherits,logical(1),"try-error")))
   passed <- passed+sum(unlist(z)=="ok")
   say("Cohort-specific spline through",max(gg),"successful",passed)
 }
 stopifnot(passed>=.95*B)
}
