# Observed cohort summaries and post hoc age-aligned checks, using the same
# full-frame Rao-Wu weights as the model fits. Columns: estimate, then replicates.
describe <- function(){
 x <- copy(women)
 ok <- x[ok==TRUE]
 f <- copy(frame)
 f[,nraw:=.N,by=.(year,raw)]
 writeout(f[,.(psus=.N,represented=sum(eligible),zero=sum(!eligible),
                source_strata=uniqueN(raw),single_before=sum(nraw==1L),pools=uniqueN(stratum),
                single_after=sum(nh==1L),two_psu=sum(nh==2L)/2),by=year],"design")
 cutflow <- function(d,label){
  vals <- c(raw=nrow(d),missing_school=sum(is.na(d$sec)),
            missing_religion=sum(!is.na(d$sec)&is.na(d$religion)),complete=sum(d$ok),
            reached15=sum(d$ok & d$age>=15),reached18=sum(d$ok & d$age>=18),reached20=sum(d$ok & d$age>=20),
            aged20_24=sum(d$ok & d$age>=20 & d$age<25),aged25_29=sum(d$ok & d$age>=25 & d$age<30),
            aged30_34=sum(d$ok & d$age>=30 & d$age<35),early_floor=sum(d$ok & d$birth<10.01),
            sec_missing_year=sum(is.na(d$edyrs) & d$medu>=2),primary_missing_year=sum(is.na(d$edyrs) & d$medu<2))
  data.table(sample=label,stage=names(vals),n=unname(vals))
 }
 writeout(rbindlist(c(list(cutflow(x,"all"),cutflow(x[target==TRUE],"model")),
                     lapply(sort(unique(x$dec)),function(j) cutflow(x[dec==j],paste0(j,"s"))))),"flow")
 writeout(x[,.(raw=.N,no_school=sum(is.na(sec)),no_religion=sum(!is.na(sec)&is.na(religion)),
     left=sum(ok),low_age=sum(ok & birth<10.01),wt=sum(wt[ok])),by=year],"round_flow")
 writeout(dcast(ok,dec~year,fun.aggregate=length,value.var="idx",fill=0L),"cohort_survey")
 writeout(ok[,.(n=.N,minimum=min(age),maximum=max(age),first_year=min(byear),last_year=max(byear),
   r15=sum(age>=15),r18=sum(age>=18),r20=sum(age>=20),r30=sum(age>=30),event=sum(event),
   censored30=sum(age<30 & event==0),secondary=sum(sec),pct=weighted.mean(100*sec,wt),
   share=sum(wt)),by=.(dec,year)][order(dec,year)],"age_support")
 writeout(ok[target==TRUE,.(n=.N,reached30=sum(age>=30),pre30censored=sum(age<30&event==0),
    sec=sum(sec),births_if_sec=sum(event*sec),school_pct=weighted.mean(100*sec,wt),n_psu=uniqueN(idx),
    n_sec_psu=uniqueN(idx[sec==1L]),union_missing=sum(is.na(unionage)),early_floor=sum(birth<10.01)),
    by=.(dec,zone)][order(dec,zone)],"zone_support")
 pc <- ok[target==TRUE,.(mass=sum(wt),both=uniqueN(A)==2,both2=uniqueN(2*A+sec)==4),by=.(zone,year,urban,religion)]
 prof <- function(y) y[,.(profiles=.N,shared=sum(both),both_education=sum(both2),
                  shared_pct=100*sum(mass[both])/sum(mass),both_education_pct=100*sum(mass[both2])/sum(mass))]
 writeout(rbind(cbind(zone="Nigeria",prof(pc)),pc[,prof(.SD),by=zone]),"overlap")
 rnk <- function(d){a <- model.matrix(~A+factor(year),d);c(qr(a)$rank,ncol(a))}
 ranks <- rbind(rnk(D),rnk(D[D$year!=2008,]))
 writeout(data.table(model=c("all","no_2008"),rank=ranks[,1],columns=ranks[,2],
                     records=c(nrow(D),sum(D$year!=2008))),"ranks")
 stopifnot(sum(D$A==1 & D$year<2008)==0L, ranks[2,1]<ranks[2,2])
 # Weighted sums of PSU contributions for every replicate, including the point estimate.
 W <- cbind(1,M)
 multi <- function(i,j,value,n) as.matrix(Matrix::sparseMatrix(i=as.integer(i),j=j,x=value,
                                             dims=c(n,nrow(W))) %*% W)
 ui <- function(V){
  stopifnot(is.matrix(V),all(is.finite(V)),ncol(V)==B+1L)
  qb <- t(apply(V[,-1,drop=FALSE],1,verified_percentile,p=c(.025,.975)))
  data.table(est=V[,1],lo=qb[,1],hi=qb[,2],se=apply(V[,-1,drop=FALSE],1,sd))
 }
 simul <- function(v){
  # Two-sided, bootstrap maximum absolute standardized deviation, constant replicate-based SE.
  a <- ui(v); pos <- a$se>0
  stopifnot(all(pos))
  z <- abs((v[,-1,drop=FALSE]-a$est)/a$se)
  crit <- verified_percentile(apply(z,2,max),.95)
  a[,":="(sim_lo=est-crit*se,sim_hi=est+crit*se,critical=crit,n_family=nrow(v))]
  a
 }
 # Weighted KM by month of age. Event before censoring at the same age.
 km <- lapply(sort(unique(ok$dec)),function(y){
  dat <- ok[dec==y]; t <- dat$t_fb
  times <- sort(unique(t[t<=20])); nt <- length(times)
  tt <- match(t,times,nomatch=nt+1L)
  exits <- multi(tt,dat$idx,dat$wt,nt+1L)
  events <- multi(tt,dat$idx,dat$wt*dat$event,nt+1L)
  risk <- colSums(exits); surv <- rep(1,ncol(W)); res <- list(); k <- 1
  for(h in c(15,18,20)){
    while(k<=nt && times[k]<=h) {
     stopifnot(min(risk)>0,min(risk-events[k,])>= -1e-8)
     surv <- surv*(1-events[k,]/risk); risk <- risk-exits[k,]; k <- k+1L
    }
    nr <- sum(t>=h)
    stopifnot(nr>=25L)
    res[[as.character(h)]] <- cbind(data.table(dec=y,h=h,n=nrow(dat),risk_n=nr,risk_w=sum(dat$wt[t>=h]),
                reached=sum(dat$age>=h),events=sum(t<=h & dat$event==1)),ui(matrix(100*(1-surv),nrow=1)))
  }
  rbindlist(res)
 })
 writeout(rbindlist(km),"km")
 # Use a common sample for all three thresholds, then alternative samples for robustness.
 x[,":="(by15=100*(had==1 & birth<=15),by18=100*(had==1 & birth<=18),by20=100*(had==1 & birth<=20),
         pct_sec=100*sec,rm30=10+time,b15=100*(had==1 & birth<15),b18=100*(had==1 & birth<18),
         b20=100*(had==1 & birth<20),gain15_20=100*(had==1 & birth>15 & birth<=20))]
 designs <- list(reached20=x[ok & age>=20 & dec%in%c(1950,1980,1990)],
                 age20_24=x[ok & age>=20 & age<25 & dec%in%c(1980,1990)],
                 age25_29=x[ok & age>=25 & age<30 & dec%in%c(1980,1990)],
                 age30_34=x[ok & age>=30 & age<35 & dec%in%c(1950,1980,1990)],
                 no_covariate_filter=x[age>=20 & dec%in%c(1950,1980,1990)],
                 common2013_24=x[ok & age>=20 & year%in%c(2013,2018,2024) & dec%in%c(1980,1990)],
                 omit1990=x[ok & age>=20 & year!=1990 & dec%in%c(1950,1990)],
                 omit_very_early=x[ok & age>=20 & birth>=10.01 & dec%in%c(1950,1980,1990)])
 for(h in c(15,18)) designs[[paste0("reached",h)]] <- x[ok & age>=h & dec%in%c(1950,1980,1990)]
 vals <- diffs <- pairs <- gap <- list()
 g <- c("Nigeria",zones)
 comp <- c("by15","by18","by20","gain15_20")
 for(label in names(designs)){
   d <- designs[[label]]
   if(label=="reached20") writeout(d[,.(n=.N,mass=sum(wt)),by=.(dec,year,zone)],"main_composition")
   vv <- c(comp,"pct_sec")
   if(label=="reached15") vv <- "by15"
   if(label=="reached18") vv <- "by18"
   if(label=="reached20") vv <- c(vv,"b15","b18","b20")
   if(label=="age30_34") vv <- c(vv,"rm30")
   if(label=="no_covariate_filter") vv <- comp
   # Two rows per woman (country and zone), assigned explicitly by domain.
   keys <- CJ(dec=sort(unique(d$dec)),area=g,sorted=FALSE)
   idx <- match(d$dec,unique(keys$dec))
   ii <- c((idx-1L)*length(g)+1L,(idx-1L)*length(g)+1L+as.integer(d$zone))
   n <- nrow(keys); keys[,n_obs:=tabulate(ii,n)]
   agg <- function(value) multi(ii,rep(d$idx,2),rep(d$wt*value,2),n)
   den <- agg(1); stopifnot(min(den)>0,min(keys$n_obs)>=25L)
   tmp <- lapply(vv,function(v) agg(d[[v]])/den)
   names(tmp) <- vv
   vals[[label]] <- rbindlist(lapply(vv,function(v) cbind(data.table(sample=label,outcome=v),keys,ui(tmp[[v]]))))
   for(first in setdiff(unique(keys$dec),1990)){
     key <- paste(label,first)
     changes <- lapply(tmp,function(u) u[keys$dec==1990,,drop=FALSE]-u[keys$dec==first,,drop=FALSE])
     changes <- do.call(rbind,changes)
     tags <- data.table(sample=label,earlier=first,later=1990,outcome=rep(vv,each=length(g)),area=rep(g,length(vv)))
     ans <- cbind(tags,ui(changes))
     if(label=="reached20"){
      s <- tags$outcome%in%comp
      aa <- simul(changes[s,])
      ans[s,c("sim_lo","sim_hi","critical","n_family"):=aa[,.(sim_lo,sim_hi,critical,n_family)]]
      ij <- combn(2:7,2)
      between <- do.call(rbind,lapply(0:3,function(j) changes[ij[2,]+j*7,]-changes[ij[1,]+j*7,]))
      pairs[[key]] <- cbind(data.table(earlier=first,later=1990,outcome=rep(comp,each=15),
                       left=rep(g[ij[2,]],4),right=rep(g[ij[1,]],4)),simul(between))
     }
     diffs[[key]] <- ans
   }
 }
 writeout(rbindlist(vals),"observed")
 writeout(rbindlist(diffs,fill=TRUE),"changes")
 writeout(rbindlist(pairs),"between_zones")
 # National stratification by schooling at interview. These are associations, not causal contrasts.
 for(label in c("reached20","age20_24","age25_29","age30_34")){
  d <- designs[[label]]
  for(j in sort(unique(d$dec))){
   w <- d[dec==j]
   sr <- w$sec+1L
   sums <- function(v) multi(sr,w$idx,w$wt*v,2L)
   mass <- sums(1)
   stopifnot(min(mass)>0)
   for(v in comp){
    p <- sums(w[[v]])/mass
    val <- rbind(p,p[2,]-p[1,])
    gap[[paste(label,j,v)]] <- cbind(data.table(sample=label,dec=j,outcome=v,
        schooling=c("below","secondary","gap"),n=c(tabulate(sr,nbins=2),nrow(w))),ui(val))
   }
  }
 }
 writeout(rbindlist(gap),"schooling")
 # Exact birth-event and interview-age counts, all recomputed.
 writeout(rbindlist(lapply(names(designs),function(k) designs[[k]][,.(sample=k,n=.N,mass=sum(wt),
         events15=sum(by15>0),events18=sum(by18>0),events20=sum(by20>0)),by=.(dec,zone)])),"denominators")
 capture.output(sessionInfo(),file=file.path(out,"R_session_description.txt"))
}
