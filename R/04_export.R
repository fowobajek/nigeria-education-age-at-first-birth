# Summarise completed fits only. Keep all attempt identifiers, warnings and failures.
export_models <- function(){
 files <- file.path(cp,sprintf("draw_%04d.rds",0:B))
 stopifnot(length(files)==1001L,all(file.exists(files)))
 reps <- lapply(files,readRDS)
 stopifnot(all(vapply(reps,function(x) identical(names(x),specs),logical(1))))
 optional <- function(z,k) if(is.null(z[[k]])) NA_real_ else as.numeric(z[[k]])
 status <- rbindlist(lapply(specs,function(s) {
  vs <- lapply(reps,"[[",s)
  data.table(spec=s,draw=0:B,status=vapply(vs,"[[","","status"),warnings=vapply(vs,"[[","","warnings"),
     gradient=vapply(vs,optional,0.0,k="grad"),max_abs_coefficient=vapply(vs,optional,0.0,k="max_abs"),
     positive_records=vapply(vs,optional,0.0,k="n"))
 }))
 writeout(status,"fit_status")
 check <- status[draw>0,.(attempted=.N,success=sum(status=="ok"),failed=sum(status!="ok"),
             with_warning=sum(warnings!=""),max_gradient=max(gradient,na.rm=TRUE)),by=spec]
 writeout(check,"fit_counts")
 stopifnot(all(status[draw==0]$status=="ok"),min(check$success)>=ceiling(.95*B))
 joint_ok <- status[draw>0,.(all_ok=all(status=="ok")),by=draw]
 writeout(joint_ok,"joint_completion")
 stopifnot(sum(joint_ok$all_ok)>=ceiling(.95*B))
 # Use a common set across model comparisons so each column is paired.
 use <- c(0L,joint_ok[all_ok==TRUE,draw])
 rr <- reps[use+1L]
 agg <- list(); paragg <- list(); fit <- list()
 for(s in specs){
   q <- lapply(rr,"[[",s)
   mat <- lapply(q,"[[","est")
   z <- do.call(rbind,mat)
   stopifnot(max(abs(z[,"q11"]-z[,"q00"]-z[,"total"]))<1e-8,
             max(abs(z[,"total"]-z[,"school_late"]-z[,"resid_late"]))<1e-8,
             max(abs(z[,"total"]-z[,"school_early"]-z[,"resid_early"]))<1e-8,
             max(abs(z[,"order_diff"]-(z[,"school_late"]-z[,"school_early"])))<1e-8)
   dt <- data.table(spec=s,draw=rep(use,each=nrow(mat[[1]])),area=rep(rownames(mat[[1]]),length(use)),z)
   # No zonal ratios or ratio intervals where the denominator is unstable.
   agg[[s]] <- dt
   fit[[s]] <- data.table(spec=s,records=q[[1]]$n,df=sw(s),aic=q[[1]]$AIC,
                          log_knots=paste(sprintf("%.12g",knots[[s]]),collapse=" "))
   if(s=="school") for(k in c("school","survival")){
     pars <- do.call(rbind,lapply(q,function(t)t$params[[k]]))
     paragg[[k]] <- melt(data.table(model=k,draw=use,pars),id.vars=c("model","draw"),
                            variable.name="term",value.name="coefficient",variable.factor=FALSE)
   }
 }
 dx <- rbindlist(agg)
 res <- melt(dx,id.vars=c("spec","draw","area"),variable.name="term",value.name="val",variable.factor=FALSE)
 res <- res[term!="ratio" | spec=="school"]
 # Never discard valid absolute estimates to save a ratio with a zero denominator.
 if(any(!is.finite(res[term=="ratio",val]))) res <- res[term!="ratio"]
 stopifnot(all(is.finite(res$val)))
 # Aggregate estimates only. Replicate arrays and individual-level inputs stay local.
 calc <- function(a,b) {
   stopifnot(sum(b==0L)==1L,all(is.finite(a)))
   x <- a[b!=0]; endpoints <- verified_percentile(x,c(.025,.975))
   list(est=a[b==0L],lo=endpoints[1],hi=endpoints[2],se=sd(x),success=length(x))
 }
 ci <- res[,calc(val,draw),by=.(spec,area,term)]
 coefci <- rbindlist(paragg)[,calc(coefficient,draw),by=.(model,term)]
 bounds <- ci[spec=="school" & term=="total",c(lo,hi)]
 if(bounds[1]<=0 && bounds[2]>=0){
   ci <- ci[term!="ratio"]
   res <- res[term!="ratio"]
 }
 # The age difference, not its ratio, is the working-plan estimand.
 writeout(ci,"model_components")
 writeout(ci[spec=="school" & term%in%c("q00","q11","total","school_late","resid_late")],"sap3_primary_estimand")
 writeout(coefci,"coefficients")
 writeout(rbindlist(fit),"model_settings")
 # Pre-specified functional form comparisons and the post hoc paired differences.
 v <- dcast(res[area=="Nigeria" & term%in%c("school_late","total")],term+draw~spec,value.var="val")
 delta <- rbindlist(lapply(c("df3","df5","level","omit1990"),function(m) {
   z <- v[,.(term,draw,change=get(m)-school)]
   cbind(data.table(alternative=m),z[,calc(change,draw),by=term])
 }))
 writeout(delta,"model_differences")
 writeout(data.table(decade=c(1950,1990),n=c(sum(D$A==0),sum(D$A==1)),
   before2008=c(sum(D$A==0 & D$year<2008),sum(D$A==1 & D$year<2008))),"round_restriction")
 # Bootstrapped contrasts between each pair of zones in the original interaction model.
 byzone <- dcast(res[spec=="zone" & term=="total"],draw~area,value.var="val")
 pp <- combn(zones,2,simplify=FALSE)
 comp <- rbindlist(lapply(pp,function(u)cbind(data.table(left=u[2],right=u[1]),
                    as.data.table(calc(byzone[[u[2]]]-byzone[[u[1]]],byzone$draw)))))
 writeout(comp,"model_between_zones")
 # Default R percentiles, repeated independently by linear interpolation at exact order statistics.
 pct <- function(x,p){x<-sort(x);h<-1+(length(x)-1)*p;a<-floor(h);x[a]+(h-a)*(x[ceiling(h)]-x[a])}
 for(u in list(res[,.(spec,area,term,draw,val)],rbindlist(paragg)[,.(spec=model,area="Nigeria",term,draw,val=coefficient)])){
   alt <- u[draw>0,.(lo=pct(val,.025),hi=pct(val,.975)),by=.(spec,area,term)]
   cmp <- if("q00"%in%alt$term) ci else coefci[,.(spec=model,area="Nigeria",term,lo,hi)]
   tt <- merge(alt,cmp,by=c("spec","area","term"))
   stopifnot(nrow(tt)==nrow(alt),max(abs(tt$lo.x-tt$lo.y))<1e-10,max(abs(tt$hi.x-tt$hi.y))<1e-10)
 }
 writeout(data.table(seed=seed,B=B,complete=sum(joint_ok$all_ok),sha256=integrity$draws),"bootstrap_settings")
 capture.output(sessionInfo(),file=file.path(out,"R_session_final.txt"))
 print(check)
}
