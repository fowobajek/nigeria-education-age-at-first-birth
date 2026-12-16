# Cross-checks with alternative calculations. Only aggregates leave the routines.
validate_descriptions <- function(){
 loadcsv <- function(k) fread(file.path(out,paste0(k,".csv")))
 w <- women[ok==TRUE]
 f <- frame
 ann <- list()
 check <- function(n,x,y,tol=1e-8){
   gap <- max(abs(x-y))
   if(length(x)!=length(y) || any(!is.finite(c(x,y))) || gap>tol) stop(n,": check failed. Maximum absolute error ",gap)
   ann[[n]] <<- data.table(test=n,n=length(x),max_abs_error=gap,tolerance=tol,status="pass")
 }
 ps <- f[,.(count=.N),by=stratum]
 check("Rescaling by stratum and replicate",as.vector(rowsum(M,f$stratum,reorder=FALSE)),
          rep(ps$count,B))
 check("Unscaled selections per draw",colSums(M*((f$nh-1)/f$nh)),rep(nrow(f)-nrow(ps),B))
 stopifnot(all(rowSums(M>0)>0L),all(f$nh>=2L))
 writeout(data.table(frame=nrow(f),eligible=sum(f$eligible),variance_strata=nrow(ps),
            raw_draws=nrow(f)-nrow(ps),min_selected=min(rowSums(M>0)),max_selected=max(rowSums(M>0)),
            all_zero=sum(rowSums(M)==0L),min_total=min(colSums(M)),max_total=max(colSums(M))),"resampling_checks")
 km <- loadcsv("km")
 cand <- rbindlist(lapply(sort(unique(w$dec)),function(j){
   dd <- w[dec==j]
   u <- summary(survfit(Surv(t_fb,had)~1,data=dd,weights=wt,se.fit=FALSE,timefix=TRUE),times=c(15,18,20))
   data.table(dec=j,h=u$time,alt=100*(1-u$surv))
 }))
 kt <- merge(km,cand,by=c("dec","h"))
 stopifnot(nrow(kt)==21L)
 check("Kaplan-Meier at three ages versus survival package",kt$est,kt$alt)
 # Direct ratios by selection, including strict thresholds. Independent of sparse matrix cell indexing.
 obs <- loadcsv("observed")
 d <- w[age>=20 & dec%in%c(1950,1980,1990)]
 spec <- list(reached20=d, age20_24=d[age<25],age25_29=d[age>=25 & age<30],age30_34=d[age>=30 & age<35],
              no_covariate_filter=women[age>=20],common2013_24=d[year>=2013],omit1990=d[year!=1990],
              omit_very_early=d[birth>=10.01],reached15=w,reached18=w[age>=18])
 alternatives <- numeric(nrow(obs)); sizes <- integer(nrow(obs))
 for(i in seq_len(nrow(obs))){
   a <- obs[i]; m <- spec[[a$sample]]
   ii <- m$dec==a$dec & (a$area=="Nigeria" | m$zone==a$area)
   b <- m$birth[ii]; born <- m$had[ii]==1L
   val <- switch(a$outcome,by15=born & b<=15,by18=born & b<=18,by20=born & b<=20,
     b15=born & b<15,b18=born & b<18,b20=born & b<20,pct_sec=m$sec[ii],
     gain15_20=born & b>15 & b<=20,rm30=pmin(30,pmax(10.01,b))/100)
   alternatives[i] <- 100*weighted.mean(val,m$wt[ii]); sizes[i] <- sum(ii)
 }
 check("Direct observed percentages and 30-year means",obs$est,alternatives)
 check("Direct denominators",obs$n_obs,sizes,0)
 changes <- loadcsv("changes")
 pp <- loadcsv("between_zones")
 k <- function(d,tag) paste(d$sample,d$area,d$outcome,tag)
 find <- function(e) alternatives[match(k(changes,e),k(obs,obs$dec))]
 check("All changes",changes$est,find(1990)-find(changes$earlier))
 h <- changes[sample=="reached20"]
 contrast <- function(a) h$est[match(paste(pp$earlier,pp$outcome,a),paste(h$earlier,h$outcome,h$area))]
 check("All between-zone contrasts",pp$est,contrast(pp$left)-contrast(pp$right))
 # Taylor SE for paired differences, centre PSU scores within full variance strata.
 tc <- list(); take <- h[earlier==1980L & !is.na(sim_lo)]
 for(i in seq_len(nrow(take))){
   v <- take[i]; z <- d[(zone==v$area | v$area=="Nigeria") & dec>=1980L]
   case <- switch(v$outcome,by15=z$birth<=15,by18=z$birth<=18,by20=z$birth<=20,gain15_20=z$birth>15 & z$birth<=20)
   z[,y:=as.numeric(had==1L & case)*100]
   scores <- z[,.(idx,influence=(1-2*(dec==1980L))*wt*(y-weighted.mean(y,wt))/sum(wt)),by=dec]
   inf <- copy(f[,.(idx,stratum,nh)]); inf[,u:=0]
   inf[scores[,.(v=sum(influence)),by=idx],on="idx",u:=i.v]
   vv <- inf[,.(s=.N/(.N-1)*sum((u-mean(u))^2)),by=stratum]
   tc[[i]] <- v[,.(area,outcome,est,se_boot=se,se_taylor=sqrt(sum(vv$s)),ratio=se/sqrt(sum(vv$s)))]
 }
 ts <- rbindlist(tc)
 writeout(ts,"taylor_check")
 stopifnot(nrow(ts)==28L,all(is.finite(ts$ratio)))
 # Cross-check 24-cell records and both nested partitions against arithmetic on tabulated totals.
 cell <- loadcsv("cell_rates")
 cmp <- loadcsv("composition")
 close <- function(a,b) stopifnot(max(abs(a-b))<1e-8)
 recheck <- numeric(0); ref <- numeric(0)
 for(sm in c("reached20","only2024")) for(oc in c("by15","by18","by20","gain15_20")){
   cc <- cell[sample==sm & outcome==oc]
   ss <- cmp[sample==sm & outcome==oc]; target <- setNames(ss$est,ss$quantity)
   rate <- function(dt) sum(dt$mass*dt$est)/sum(dt$mass)
   group <- cc[,.(rate=rate(.SD),wt=sum(mass),high=sum(mass[school==1])/sum(mass),rl=est[school==0],rh=est[school==1]),by=.(dec,area)]
   group[,fraction:=wt/sum(wt),by=dec]
   paired <- merge(group[dec==1980],group[dec==1990],by="area")
   with(paired,{
     # Compute within-zone schooling change by averaging two separate reweightings.
     mid <- (fraction.x+fraction.y)/2
     later_mix_old_rate <- high.y*rh.x+(1-high.y)*rl.x
     older_mix_new_rate <- high.x*rh.y+(1-high.x)*rl.y
     part <- sum(mid*(later_mix_old_rate-rate.x+rate.y-older_mix_new_rate)/2)
     change <- sum(mid*(rate.y-rate.x))
     net <- rate(cc[dec==1990])-rate(cc[dec==1980])
     close(c(net,change,net-change,part,change-part),target[c("diff","within","zone_mix","education_mix","within_cells")])
   })
   recheck <- c(recheck,rate(cc[dec==1980]),rate(cc[dec==1990]))
   ref <- c(ref,target[c("earlier","later")])
 }
 check("Pooled and latest survey from education-by-zone cells",ref,recheck)
 chk <- d[year%in%c(2008L,2018L) & age<28 & dec>=1980L]
 matchtab <- loadcsv("matched_ages")
 cand <- c(); vals <- c()
 for(a in c("Nigeria",zones)) for(occ in c("by15","by18","by20","gain15_20","pct_sec")){
  seqs <- sapply(c(2008,2018),function(yr){
    zz <- chk[year==yr & (zone==a | a=="Nigeria")]
    outcome <- with(zz,switch(occ,by15=had & birth<=15,by18=had & birth<=18,by20=had & birth<=20,
           gain15_20=had & birth>15 & birth<=20,pct_sec=sec))
    mean(sapply(20:27,function(k){
      take <- floor(zz$age)==k
      100*weighted.mean(outcome[take],zz$wt[take])
    }))
  })
  cand <- c(cand,seqs,diff(seqs)); vals <- c(vals,matchtab[area==a & outcome==occ,est])
 }
 check("Age-matched calculations from separate single-year means",vals,cand)
 writeout(rbindlist(ann),"descriptive_validation")
 writeout(w[,.(records=.N,earliest_birth_below_floor=sum(birth<10.01),reached20=sum(age>=20),
            reached30=sum(age>=30),pre30_censored=sum(event==0 & age<30),births_by30=sum(event),
            union_before18=sum(union18),no_union_age=sum(is.na(unionage)),school=sum(sec),
            sec_pct=weighted.mean(100*sec,wt),min_age=min(age),max_age=max(age)),by=dec][order(dec)],"cohort_profile")
 print(rbindlist(ann))
}

# Refit on full data via explicit formulae, then integrate survival predictions on
# an expanded time-by-profile grid without the proportionality shortcut.
validate_points <- function(){
 point <- readRDS(file.path(cp,"draw_0000.rds"))
 allfits <- lapply(specs,function(s){
  d <- D
  if(s=="omit1990") d <- d[d$year!=1990,]
  d$w <- d$wt/mean(d$wt)
  d$M <- factor(switch(s,joint=paste0(d$sec,d$union18),level=as.integer(d$medu>=2),d$sec))
  if(s=="zone"){
    fm <- M~A*zone+religion+urban+factor(year)
    fy <- Surv(time,event)~A*M*zone+religion+urban+factor(year)
  } else {
    fm <- M~A+zone+religion+urban+factor(year)
    fy <- Surv(time,event)~A*M+zone+religion+urban+factor(year)
  }
  school <- multinom(fm,weights=w,data=d,trace=FALSE,maxit=500L)
  k <- quantile(log(d$time[d$event==1]),(0:sw(s))/sw(s),names=FALSE)
  fn <- as.formula(substitute(~nsx(log(time),knots=K,Boundary.knots=B),
                 list(K=k[2:sw(s)],B=range(k))))
  model <- stpm2(fy,weights=w,data=d,smooth.formula=fn)
  stopifnot(school$convergence==0L,model@details$convergence==0L)
  sub <- aggregate(wt~zone+religion+urban+year,data=d,FUN=sum)
  lev <- levels(d$M)
  pred <- lapply(0:1,function(cohort){
   sub$A <- cohort
   probs <- predict(school,newdata=sub,type="probs")
   if(is.null(dim(probs))) probs <- cbind(1-probs,probs)
   means <- vapply(lev,function(level){
     grid <- seq(.25,20,by=.25)
     z <- sub[rep(seq_len(nrow(sub)),each=length(grid)),,drop=FALSE]
     z$M <- factor(level,levels=lev)
     z$time <- rep(grid,times=nrow(sub))
     S <- as.numeric(predict(model,newdata=z,type="surv"))
     stopifnot(min(S)>=0,max(S)<=1,all(is.finite(S)))
     colSums((rbind(1,matrix(S,nrow=80L))[-1L,,drop=FALSE]+rbind(1,matrix(S,nrow=80L))[-81L,,drop=FALSE])/8)+10
   },numeric(nrow(sub)))
   list(probs=probs,means=means)
  })
  q <- cbind(q00=rowSums(pred[[1]]$probs*pred[[1]]$means),
             q01=rowSums(pred[[2]]$probs*pred[[1]]$means),
             q10=rowSums(pred[[1]]$probs*pred[[2]]$means),
             q11=rowSums(pred[[2]]$probs*pred[[2]]$means))
  id <- if(s=="zone") as.character(sub$zone) else rep("Nigeria",nrow(sub))
  m <- do.call(rbind,lapply(rownames(point[[s]]$est),function(g){
     ii <- id==g
     apply(q[ii,,drop=FALSE],2,weighted.mean,w=sub$wt[ii])
  }))
  ref <- point[[s]]$est[,colnames(q),drop=FALSE]
  stopifnot(all(is.finite(m)),max(abs(m-ref))<1e-5)
  data.table(spec=s,area=rownames(ref),comparisons=4L,
             max_abs_error=apply(abs(m-ref),1,max),tolerance=1e-5,status="pass")
 })
 z <- rbindlist(allfits)
 writeout(z,"explicit_grid_check"); print(z)
}

