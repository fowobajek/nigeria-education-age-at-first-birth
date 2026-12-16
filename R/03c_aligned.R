# Post hoc check: surveys ten years apart, the same eight completed interview ages.
# No imputation for an empty cell. Keep a second national standard at a common zone mix within age.
aligned <- function(){
 a <- copy(women[ok & year %in% c(2008L,2018L) & age>=20 & age<28])
 stopifnot(all(a$dec==a$year-28L))
 a[,j:=floor(age)-19L]
 a[,u:=as.integer(zone)+6L*(j-1L)+48L*A]
 stopifnot(min(tabulate(a$u,nbins=96))>0L)
 a[,":="(by15=100*(had==1 & birth<=15),by18=100*(had==1 & birth<=18),
         by20=100*(had==1 & birth<=20),pct_sec=100*sec)]
 a[,gain15_20:=by20-by15]
 writeout(a[,.(n=.N,n_psu=uniqueN(idx),min_by=min(byear),max_by=max(byear),wt=sum(wt)),
            by=.(dec,year,age=floor(age),zone)][order(dec,age,zone)],"matched_cells")
 W <- cbind(1,M)
 multi <- function(v) as.matrix(Matrix::sparseMatrix(i=a$u,j=a$idx,x=a$wt*v,dims=c(96,nrow(W))) %*% W)
 den <- multi(1)
 stopifnot(min(den)>0)
 area <- c("Nigeria",zones,"Nigeria_fixed_zone")
 rown <- function(decade) {
   d <- a[dec==decade]
   c(nrow(d),tabulate(as.integer(d$zone),nbins=6),nrow(d))
 }
 ui <- function(V){
  stopifnot(nrow(V)==length(area),all(is.finite(V)),ncol(V)==B+1)
  q <- t(apply(V[,-1,drop=FALSE],1,verified_percentile,p=c(.025,.975)))
  data.table(area=area,est=V[,1],lo=q[,1],hi=q[,2],se=apply(V[,-1,drop=FALSE],1,sd))
 }
 tab <- rbindlist(lapply(c("by15","by18","by20","gain15_20","pct_sec"),function(v){
    num <- multi(a[[v]])
    each_age <- lapply(0:7,function(j){
      e <- 6L*j+1:6; l <- e+48L
      z <- (sweep(den[e,],2,colSums(den[e,]),"/")+sweep(den[l,],2,colSums(den[l,]),"/"))/2
      one <- function(i){
        p <- num[i,]/den[i,]
        rbind(colSums(num[i,])/colSums(den[i,]),p,colSums(p*z))
      }
      rbind(one(e),one(l))
    })
    m <- Reduce("+",each_age)/8
    u <- m[1:8,]; w <- m[9:16,]
    measures <- list(earlier=u,later=w,diff=w-u)
    rbindlist(lapply(names(measures),function(meas)cbind(data.table(outcome=v,quantity=meas,
                       n0=rown(1980L),n1=rown(1990L)),ui(measures[[meas]]))))
 }))
 writeout(tab,"matched_ages")
}
