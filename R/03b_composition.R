# Additional post hoc check of the mix of zones and educational strata.
# All cell weights and rates are recomputed under every draw.
composition <- function(){
 d <- copy(women[ok & dec%in%c(1980,1990) & age>=20])
 d[,":="(by15=100*(had==1 & birth<=15),by18=100*(had==1 & birth<=18),by20=100*(had==1 & birth<=20))]
 d[,gain15_20:=by20-by15]
 W <- cbind(1,M)
 samples <- list(reached20=d,only2024=d[year==2024],common2013_24=d[year>=2013],
                 equal_surveys=d[year>=2013],age20_24=d[age<25],age25_29=d[age>=25 & age<30],
                 age30_34=d[age>=30 & age<35])
 ans <- list(); zonesummary <- list(); detail <- list()
 ui <- function(V){
  stopifnot(is.matrix(V),all(is.finite(V)),ncol(V)==B+1L)
  qb <- t(apply(V[,-1,drop=FALSE],1,verified_percentile,p=c(.025,.975)))
  data.table(est=V[,1],lo=qb[,1],hi=qb[,2],se=apply(V[,-1,drop=FALSE],1,sd))
 }
 for(lb in names(samples)){
  a <- samples[[lb]]
  cell <- as.integer(a$zone) + 6L*a$sec + 12L*a$A
  stopifnot(min(tabulate(cell,nbins=24L))>0L)
  sums <- function(v,mask=rep(TRUE,nrow(a))) {
    as.matrix(Matrix::sparseMatrix(i=cell[mask],j=a$idx[mask],x=(v*a$wt)[mask],dims=c(24,nrow(W))) %*% W)
  }
  g <- function(v) sums(v)
  if(lb=="equal_surveys"){
    g <- function(v) Reduce("+",lapply(c(2013L,2018L,2024L),function(y) {
       dm <- matrix(0,24,ncol(W))
       num <- sums(v,a$year==y); den <- sums(1,a$year==y)
       for(j in list(1:12,13:24)) dm[j,] <- sweep(num[j,],2,colSums(den[j,]),"/")
       dm/3
    }))
  }
  den <- g(1)
  if(!all(den>0))stop(lb,": zero joint cell in a replicate")
  calc <- function(den,num,dec){
    k <- (if(dec==1980L) 0L else 12L)+1:6
    m <- den[k,]+den[k+6,]
    p <- sweep(m,2,colSums(m),"/")
    r <- (num[k,]+num[k+6,])/m
    s <- den[k+6,]/m; rh <- num[k+6,]/den[k+6,]; rl <- num[k,]/den[k,]
    u <- colSums(den[k+6,])/colSums(m)
    ph <- sweep(den[k+6,],2,colSums(den[k+6,]),"/")
    pl <- sweep(den[k,],2,colSums(den[k,]),"/")
    list(p=p,r=r,s=s,rh=rh,rl=rl,tot=colSums(p*r),u=u,ph=ph,pl=pl,
         high=colSums(ph*rh),low=colSums(pl*rl))
  }
  for(v in c("by15","by18","by20","gain15_20")){
    num <- g(a[[v]])
    e <- calc(den,num,1980); l <- calc(den,num,1990)
    avgp <- (l$p+e$p)/2; avgs <- (l$s+e$s)/2
    z_mix <- (l$p-e$p)*(l$r+e$r)/2
    within <- avgp*(l$r-e$r)
    s_mix <- (l$s-e$s)*(l$rh+e$rh-l$rl-e$rl)/2
    net <- avgs*(l$rh-e$rh)+(1-avgs)*(l$rl-e$rl)
    # Sensitivity to nesting. First partition nationally by education, then by zone.
    avgu <- (l$u+e$u)/2
    s_mix2 <- (l$u-e$u)*(l$high+e$high-l$low-e$low)/2
    z_mix2 <- avgu*colSums((l$ph-e$ph)*(l$rh+e$rh)/2)+(1-avgu)*colSums((l$pl-e$pl)*(l$rl+e$rl)/2)
    net2 <- avgu*colSums((l$ph+e$ph)*(l$rh-e$rh)/2)+(1-avgu)*colSums((l$pl+e$pl)*(l$rl-e$rl)/2)
    check <- l$tot-e$tot
    stopifnot(max(abs(check-colSums(z_mix+within)))<1e-8,max(abs(within-avgp*(s_mix+net)))<1e-8,
              max(abs(check-s_mix2-z_mix2-net2))<1e-8)
    total <- rbind(earlier=e$tot,later=l$tot,diff=check,
       zone_mix=colSums(z_mix),within=colSums(within),education_mix=colSums(avgp*s_mix),
       within_cells=colSums(avgp*net),fixed_zone_earlier=colSums(avgp*e$r),
       fixed_zone_later=colSums(avgp*l$r),earlier_school=100*e$u,later_school=100*l$u,
       delta_school=100*(l$u-e$u),early_high=e$high,late_high=l$high,early_low=e$low,late_low=l$low,
       diff_high=l$high-e$high,diff_low=l$low-e$low,
       other_education_mix=s_mix2,other_zone_mix=z_mix2,other_within_cells=net2)
    ans[[paste(lb,v)]] <- cbind(data.table(sample=lb,outcome=v,quantity=rownames(total),
       n0=sum(a$dec==1980),n1=sum(a$dec==1990),min_cell=min(tabulate(cell,nbins=24))),ui(total))
    sub <- list(earlier=e$r,later=l$r,diff=l$r-e$r,earlier_share=100*e$p,later_share=100*l$p,
       z_mix=z_mix,within=within,education_mix=s_mix,within_cells=net,sec_early=e$s*100,sec_late=l$s*100)
    zonesummary[[paste(lb,v)]] <- rbindlist(lapply(names(sub),function(nm)
     cbind(data.table(sample=lb,outcome=v,area=zones,quantity=nm),ui(sub[[nm]]))))
    if(lb %in% c("reached20","only2024")){
      tab <- CJ(dec=c(1980,1990),school=c(0L,1L),area=zones,sorted=FALSE)
      detail[[paste(lb,v)]] <- cbind(data.table(sample=lb,outcome=v),tab,
                                      data.table(n=tabulate(cell,nbins=24),mass=den[,1]),ui(num/den))
    }
  }
 }
 writeout(rbindlist(ans),"composition")
 writeout(rbindlist(zonesummary),"zone_partition")
 writeout(rbindlist(detail),"cell_rates")
 writeout(rbindlist(lapply(names(samples),function(lb) samples[[lb]][,.(sample=lb,n=.N,min_year=min(byear),max_year=max(byear),
   age_min=min(age),age_max=max(age),med_age=median(age)),by=.(dec,year)])),"band_support")
}
