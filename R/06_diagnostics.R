# Point fit diagnostics. This is in-sample agreement, not validation in a new survey.
diagnostics <- function(){
 d <- D
 d$M <- factor(d$sec)
 d$w <- d$wt/mean(d$wt)
 k <- knots$school
 smooth <- as.formula(substitute(~nsx(log(time),knots=K,Boundary.knots=B),
                 list(K=k[2:4],B=range(k))))
 fit <- stpm2(Surv(time,event)~A*M+zone+religion+urban+factor(year),
          data=d,weights=w,smooth.formula=smooth)
 p <- multinom(M~A+zone+religion+urban+factor(year),data=d,weights=w,trace=FALSE,maxit=500L)
 cd <- aggregate(wt~zone+religion+urban+year,data=d,FUN=sum)
 probs <- sapply(0:1,function(a) predict(p,newdata=transform(cd,A=a),type="probs"))
 mu <- array(0,c(nrow(cd),2,2))
 for(a in 0:1) for(l in 0:1) {
   nd <- cd[rep(seq_len(nrow(cd)),each=160L),]
   nd$time <- rep(seq(.125,20,by=.125),nrow(cd)); nd$A <- a; nd$M <- factor(l,levels=0:1)
   grid <- matrix(as.numeric(predict(fit,newdata=nd,type="surv")),nrow=160)
   mu[,a+1L,l+1L] <- 10+.125*(.5+colSums(grid)-.5*grid[160L,])
 }
 vals <- unlist(lapply(1:2,function(a)sapply(1:2,function(b)weighted.mean(mu[,a,1]*(1-probs[,b])+mu[,a,2]*probs[,b],cd$wt))))
 tags <- c("q00","q01","q10","q11")
 pt <- unname(readRDS(file.path(cp,"draw_0000.rds"))$school$est[1,tags])
 writeout(data.table(pattern=tags,quarter_year=pt,eighth_year=vals,change=vals-pt),"integration_check")
 stopifnot(max(abs(pt-vals))<.005)
 dd <- as.data.table(d[d$age>=20,])
 tab <- rbindlist(lapply(c(15,18,20),function(h){
   nd <- as.data.frame(dd); nd$time <- h-10
   f <- 100*(1-as.numeric(predict(fit,newdata=nd,type="surv")))
   dd[,fittedpct:=f]
   one <- function(g) dd[,.(age_mark=h,n=.N,observed=weighted.mean(100*(had==1 & birth<=h),wt),
              fitted=weighted.mean(fittedpct,wt)),by=g]
   rbind(one(c("dec"))[,zone:="Nigeria"],one(c("dec","zone"))[,zone:=as.character(zone)],use.names=TRUE)
 }))
 tab[,deviation:=fitted-observed]
 writeout(tab,"milestone_fit")
 print(tab[zone=="Nigeria"])
}

interval_stability <- function(){
 ok <- fread(file.path(out,"joint_completion.csv"))[all_ok==TRUE,draw]
 stopifnot(length(ok)>=.95*B)
 rr <- lapply(file.path(cp,sprintf("draw_%04d.rds",ok)),readRDS)
 v <- do.call(rbind,lapply(rr,function(q)q$school$est))
 ref <- fread(file.path(out,"model_components.csv"))[spec=="school"]
 v <- v[,ref$term,drop=FALSE]
 parts <- list(complete=seq_along(ok),first=which(ok<=B/2),last=which(ok>B/2))
 vals <- rbindlist(lapply(names(parts),function(gg){
   ix <- parts[[gg]]
   data.table(part=gg,n=length(ix),term=colnames(v),avg=colMeans(v[ix,]),
     lo=apply(v[ix,],2,quantile,.025,names=FALSE),hi=apply(v[ix,],2,quantile,.975,names=FALSE))
 }))
 joined <- merge(vals[part=="complete"],ref,by="term")
 stopifnot(nrow(joined)==ncol(v),max(abs(joined$lo.x-joined$lo.y))<1e-8,
           max(abs(joined$hi.x-joined$hi.y))<1e-8)
 writeout(vals,"model_interval_stability")
 inspect_warnings(rr,ok)
}

# Post hoc stress test. Keep primary intervals unchanged. Drop a complete draw from
# the alternative calculation if ANY core fit emitted a warning. Thus comparisons
# use the same draws across all specifications. Check every exported component.
inspect_warnings <- function(rr,ok) {
 status <- fread(file.path(out,"fit_status.csv"))
 flagged <- status[draw%in%ok & !is.na(warnings) & nzchar(warnings),unique(draw)]
 use <- !(ok %in% flagged)
 reference <- fread(file.path(out,"model_components.csv"))
 test <- function(s,a,t) {
   values <- vapply(rr,function(r)r[[s]]$est[a,t],numeric(1))
   full <- verified_percentile(values,c(.025,.975))
   clean <- if(sum(use)>=.95*B) verified_percentile(values[use],c(.025,.975)) else c(NA_real_,NA_real_)
   c(full,clean)
 }
 q <- t(mapply(test,reference$spec,reference$area,reference$term,USE.NAMES=FALSE))
 stopifnot(nrow(q)==nrow(reference),max(abs(q[,1]-reference$lo))<1e-10,
           max(abs(q[,2]-reference$hi))<1e-10)
 reference[,":="(excluded=length(flagged),retained=sum(use),lo_clean=q[,3],hi_clean=q[,4],
                 max_endpoint_shift=pmax(abs(q[,1]-q[,3]),abs(q[,2]-q[,4])))]
 writeout(reference,"warning_sensitivity")
}
