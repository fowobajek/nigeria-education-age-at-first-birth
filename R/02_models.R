# Refit the schooling models and g-computation with shared replicate weights.
specs <- c("school","joint","zone","level","omit1990","df3","df5")
sw <- function(spec) switch(spec,df3=3L,df5=5L,4L)
# Fix natural spline knots at the full point-fit event-time quantiles for each specification.
# The same design matrix definition is used for every replicate of that specification.
spline_def <- function(d,spec){
 if(spec=="omit1990") d <- d[d$year!=1990,]
 knots <- unname(quantile(log(d$time[d$event==1]),seq(0,1,length.out=sw(spec)+1L)))
 stopifnot(all(diff(knots)>0))
 knots
}
calc_fit <- function(d0,spec,mult,kn,savecoef=TRUE) {
 wrep <- d0$wt * mult[d0$idx]
 keep <- wrep>0 & (spec!="omit1990" | d0$year!=1990)
 d <- d0[keep,,drop=FALSE]
 d$w <- wrep[keep]/mean(wrep[keep])
 d$M <- factor(if(spec=="joint") paste0(d$sec,d$union18) else if(spec=="level") as.integer(d$medu>=2) else d$sec)
 lev <- levels(d$M)
 if(nlevels(d$M)!=if(spec=="joint") 4L else 2L) stop("Lost a response level")
 if(nlevels(factor(d$year))!=if(spec=="omit1990") 5L else 6L) stop("Lost a survey")
 adj <- paste0(if(spec=="zone") " * zone" else " + zone"," + religion + urban + factor(year)")
 mf <- as.formula(paste0("M ~ A",adj))
 yf <- as.formula(paste0("Surv(time,event) ~ A * M",adj))
 mm <- multinom(mf, data=d, weights=w, trace=FALSE, maxit=500)
 if(mm$convergence!=0L || any(!is.finite(coef(mm)))) stop("Multinomial model failed")
 sm <- as.formula(substitute(~nsx(log(time),knots=KK,Boundary.knots=BB),
                  list(KK=kn[-c(1,length(kn))],BB=kn[c(1,length(kn))])))
 fy <- stpm2(yf,data=d,weights=w,smooth.formula=sm)
 if(!isTRUE(fy@details$convergence==0L) || any(!is.finite(coef(fy)))) stop("Survival model failed")
 xx <- as.data.table(d)[,.(mass=sum(w)),by=.(zone,religion,urban,year)]
 setorder(xx,zone,religion,urban,year); cd <- as.data.frame(xx)
 grid <- seq(0,20,by=.25)
 # PH model: a covariate multiplier for each profile times a common cumulative hazard.
 # Use predict() at 10 years of follow-up and at grid times to avoid a large stack.
 ref <- cd[rep(1,length(grid)-1L),]; ref$time <- grid[-1]; ref$A <- 0L
 ref$M <- factor(lev[1],lev)
 H <- as.numeric(predict(fy,newdata=ref,type="cumhaz"))
 if(any(!is.finite(H)) || any(H<=0) || min(diff(H)) < -1e-8) stop("Invalid cumulative hazard")
 H <- H/H[40L]
 probs <- list(); mu <- list()
 for(a in 0:1){
  cd$A <- a
  p <- predict(mm,newdata=cd,type="probs")
  if(length(lev)==2L) p <- cbind(1-p,p)
  if(any(!is.finite(p)) || max(abs(rowSums(p)-1))>1e-8) stop("Probability check failed")
  probs[[a+1L]] <- p
  nd <- cd[rep(seq_len(nrow(cd)),times=length(lev)),]
  nd$M <- factor(rep(lev,each=nrow(cd)),lev); nd$time <- 10
  prof <- as.numeric(predict(fy,newdata=nd,type="cumhaz"))
  if(any(!is.finite(prof)) || any(prof<=0)) stop("Profile prediction failed")
  S <- exp(-outer(prof,H))
  rm <- 10+.25*(.5+rowSums(S)-.5*S[,ncol(S)])
  if(any(rm<10 | rm>30)) stop("Restricted mean out of range")
  mu[[a+1L]] <- matrix(rm,ncol=length(lev))
 }
 qq <- function(a,b) rowSums(probs[[b+1L]]*mu[[a+1L]])
 allsec <- if(spec=="joint") {
  p <- probs[[2L]]
  (p[,1]+p[,3])*mu[[2L]][,3]+(p[,2]+p[,4])*mu[[2L]][,4]
 } else mu[[2L]][,2]
 profiles <- cbind(q00=qq(0,0),q01=qq(0,1),q10=qq(1,0),q11=qq(1,1),allsec=allsec)
 one <- function(i){
  q <- colSums(profiles[i,,drop=FALSE]*cd$mass[i])/sum(cd$mass[i])
  names(q) <- colnames(profiles)
  with(as.list(q),c(q,total=q11-q00,school_late=q11-q10,resid_late=q10-q00,
                school_early=q01-q00,resid_early=q11-q01,
                order_diff=q11-q10-q01+q00,shift_all=allsec-q11,
                ratio=if(abs(q11-q00)>1e-8) (q11-q10)/(q11-q00) else NA_real_))
 }
 group <- if(spec=="zone") split(seq_len(nrow(cd)),cd$zone) else list(Nigeria=seq_len(nrow(cd)))
 result <- do.call(rbind,lapply(group,one))
 if(any(!is.finite(result[,setdiff(colnames(result),"ratio")]))) stop("Unusable prediction")
 par <- NULL
 if(spec=="school" && savecoef){
  sc <- coef(fy); names(sc)[grepl("^nsx",names(sc))] <- paste0("spline_",seq_len(sw(spec)))
  par <- list(school=coef(mm),survival=sc)
 }
 list(est=result,params=par,grad=as.numeric(fy@details$maxgrad),max_abs=unname(max(abs(c(coef(fy),coef(mm))))),
      AIC=AIC(fy),n=nrow(d),status="ok")
}
safe_fit <- function(d,spec,m,kn){
 note <- character(0)
 v <- tryCatch(withCallingHandlers(calc_fit(d,spec,m,kn),warning=function(e){
   note <<- c(note,conditionMessage(e)); invokeRestart("muffleWarning")
 }),error=function(e) list(status=conditionMessage(e)))
 v$warnings <- paste(unique(note),collapse=" | ")
 v
}
