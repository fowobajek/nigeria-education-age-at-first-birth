# R type-7 percentiles checked against direct interpolation of ordered draws.
# Validate every percentile as it is computed, including each simultaneous critical value.
verified_percentile <- function(x,p){
 stopifnot(length(x)>=950L,all(is.finite(x)),all(p>=0 & p<=1))
 val <- unname(stats::quantile(x,p,type=7,na.rm=FALSE,names=FALSE))
 h <- 1+(length(x)-1)*p; k <- floor(h)
 xs <- sort.int(x,method="radix")
 check <- xs[k]+(h-k)*(xs[ceiling(h)]-xs[k])
 stopifnot(max(abs(val-check))<1e-10)
 val
}
