# Post hoc finite-bootstrap checks of direct estimates for the first-birth study.
# Run with run_precision.R or through the all/final stages of run_all.R.
# The historical survival and schooling models retain the original 1,000 draws.
# Build sparse totals once. No individual records or replicate arrays are written.

# Areas use later minus earlier. For each pair, subtract the second area's change.
precision_areas <- function(study) {
  frame <- study$frame
  d <- study$x[ok & dec%in%c(1980,1990) & age>=20]
  stopifnot(nrow(d)==76874L,sum(d$dec==1980L)==46550L,sum(d$dec==1990L)==30324L)
  d[,by15:=100*(had==1L & birth<=15)]
  d[,by18:=100*(had==1L & birth<=18)]
  d[,by20:=100*(had==1L & birth<=20)]
  d[,gain15_20:=by20-by15]
  outcomes <- c("by15","by18","by20","gain15_20")
  areas <- c("Nigeria",zones)
  # Tabulate event weights and denominators by PSU and zone before resampling.
  # The same PSU multiplier applies to both cohorts for any given draw.
  sums <- function(x) {
   sm <- function(v) Matrix::sparseMatrix(i=as.integer(x$zone),j=x$idx,x=v*x$wt,dims=c(6L,nrow(frame)))
   do.call(rbind, c(list(sm(1)),lapply(outcomes,function(h)sm(x[[h]]))))
  }
  early <- sums(d[dec==1980L])
  late <- sums(d[dec==1990L])
  rm(d,study)
  rates <- function(x,M){
   z <- as.matrix(x%*%M)
   mass <- z[1:6,,drop=FALSE]
   stopifnot(all(mass>0))
   do.call(rbind,lapply(seq_along(outcomes),function(h) {
    num <- z[6L*h+seq_len(6L),,drop=FALSE]
    rbind(colSums(num)/colSums(mass),num/mass)
   }))
  }
  ij <- combn(2:7,2)
  metadata <- rbind(data.frame(family="areas",area=rep(areas,4),outcome=rep(outcomes,each=7)),
                    data.frame(family="pairs",area=rep(paste(areas[ij[2,]],"minus",areas[ij[1,]]),4),
                               outcome=rep(outcomes,each=15)))
  contrasts <- function(M){
   delta <- rates(late,M)-rates(early,M)
   pairs <- do.call(rbind,lapply(0:3,function(j) delta[ij[2,]+j*7L,,drop=FALSE]-delta[ij[1,]+j*7L,,drop=FALSE]))
   rbind(delta,pairs)
  }
  list(calculate=contrasts,keys=metadata)
}

# Rows correspond to Table 3, Figure 3, Table 4, the direct column of Table 6,
# and the reported changes under outcome-specific ages and a strict birthday cut-off.
# Repeated entries in different displays are deliberately retained for reconciliation.
precision_pointwise <- function(study) {
  frame <- study$frame
  d <- study$x[ok & dec%in%c(1980,1990) & age>=20]
  stopifnot(nrow(d)==76874L,sum(d$dec==1980L)==46550L,sum(d$dec==1990L)==30324L)
  d[,by15:=100*(had==1L & birth<=15)]
  d[,by18:=100*(had==1L & birth<=18)]
  d[,by20:=100*(had==1L & birth<=20)]
  d[,b20:=100*(had==1L & birth<20)]
  # Construct sparse sums by PSU and group. The calculator only sees weighted sums.
  sm <- function(x,idx,val,n) Matrix::sparseMatrix(i=idx,j=x$idx,x=x$wt*val,dims=c(n,nrow(frame)))
  sp <- function(x,idx,n,k) do.call(rbind,lapply(c("mass",k),function(v) sm(x,idx,if(v=="mass")1 else x[[v]],n)))
  tot <- sp(d,as.integer(d$zone)+6L*d$sec+12L*d$A,24,c("by15","by18","by20"))
  # Changes for each schooling stratum, and a symmetric partition in each order.
  cell <- function(m,num) {
   a <- 1:6;b <- 7:12
   zd <- m[a,,drop=FALSE]+m[b,,drop=FALSE]
   ed <- rbind(colSums(m[a,,drop=FALSE]),colSums(m[b,,drop=FALSE]))
   zs <- sweep(zd,2,colSums(zd),"/");es <- sweep(ed,2,colSums(ed),"/")
   zr <- (num[a,,drop=FALSE]+num[b,,drop=FALSE])/zd
   er <- rbind(colSums(num[a,,drop=FALSE]),colSums(num[b,,drop=FALSE]))/ed
   list(zs=zs,es=es,zr=zr,er=er,r=num/m,p=colSums(num)/colSums(m),
        edu_in_zone=m/rbind(zd,zd),zone_in_edu=m/ed[rep(1:2,each=6),,drop=FALSE])
  }
  partition <- function(A,j) {
   h <- 1:12;k <- h+12
   a <- cell(A[h,,drop=FALSE],A[h+24*j,,drop=FALSE]);b <- cell(A[k,,drop=FALSE],A[k+24*j,,drop=FALSE])
   d <- b$p-a$p;zm <- colSums((b$zs-a$zs)*(b$zr+a$zr)/2)
   em <- colSums((b$es-a$es)*(b$er+a$er)/2)
   eiz <- colSums((b$edu_in_zone-a$edu_in_zone)*(a$r+b$r)/2*(b$zs+a$zs)[rep(1:6,2),,drop=FALSE]/2)
   zie <- colSums((b$zone_in_edu-a$zone_in_edu)*(a$r+b$r)/2*(b$es+a$es)[rep(1:2,each=6),,drop=FALSE]/2)
   res <- rbind(early_low=a$er[1,],late_low=b$er[1,],diff_low=b$er[1,]-a$er[1,],
    early_high=a$er[2,],late_high=b$er[2,],diff_high=b$er[2,]-a$er[2,],
    diff=d,zone_mix=zm,within=d-zm,education_mix=eiz,within_cells=d-zm-eiz,
    other_education_mix=em,other_zone_mix=zie,other_within_cells=d-em-zie)
   rownames(res) <- paste0("Table 3 | ",c("by15","by18","by20")[j]," | ",rownames(res))
   if(j==3)for(co in c(1980,1990)){
     u <- if(co==1980)a else b
     g <- rbind(u$er[1,],u$r[1:6,,drop=FALSE],u$er[2,],u$r[7:12,,drop=FALSE])
     rownames(g) <- paste("Figure 3",co,rep(c("Nigeria",zones),2),rep(c("below","met"),each=7),sep=" | ")
     res <- rbind(res,g)
   }
   res
  }
  # Age and round restrictions, including standardisation at each interview age.
  ss <- function(x)sp(x,as.integer(x$zone)+6L*x$A,12,c("by15","by20"))
  samples <- list(reached20=ss(d),common2013_24=ss(d[year>=2013]),only2024=ss(d[year==2024]),
   age20_24=ss(d[age<25]),age25_29=ss(d[age>=25 & age<30]),age30_34=ss(d[age>=30 & age<35]))
  equal <- lapply(c(2013L,2018L,2024L),function(yr)ss(d[year==yr]))
  matched <- lapply(20:27,function(k)ss(d[year%in%c(2008L,2018L) & floor(age)==k]))
  six <- function(a) {
   t <- lapply(list(1:6,7:12),function(i){
    m <- a[i,,drop=FALSE]; v <- a[i+24,,drop=FALSE]; D <- colSums(m)
    list(p=colSums(a[i+12,,drop=FALSE])/D,q=colSums(v)/D,mix=sweep(m,2,D,"/"),r=v/m)
   })
   x <- t[[1]];y <- t[[2]]
   rbind(by15=y$p-x$p,by20=y$q-x$q,fixed=colSums((y$r-x$r)*(y$mix+x$mix)/2))
  }
  norm <- function(m) {
   for(i in list(1:6,7:12)){
    idx <- c(i,i+12,i+24)
    m[idx,] <- sweep(m[idx,,drop=FALSE],2,colSums(m[i,,drop=FALSE]),"/")
   }
   m/3
  }
  h <- study$x[ok & target & age>=30 & age<35]
  # The same 10.01-year minimum is used for direct and modelled restricted means.
  h[,rm:=pmax(10.01,pmin(birth,30))]
  cr <- sp(h,as.integer(h$zone)+6L*h$A,12,"rm")
  other <- list()
  for(k in c(15,18)) {
   z <- study$x[ok & dec%in%c(1980,1990) & age>=k]
   z[,indicator:=100*(had==1L & birth<=k)]
   other[[paste0("reached",k)]] <- sp(z,1L+z$A,2,"indicator")
  }
  other$strict_before_20 <- sp(d,1L+d$A,2,"b20")
  rm(d,study,z,h)
  compute <- function(M) {
   f <- function(g)as.matrix(g%*%M)
   A <- f(tot)
   a <- do.call(rbind,lapply(1:3,function(j)partition(A,j)))
   s <- lapply(samples,function(x)six(f(x)))
   s$equal_surveys <- six(Reduce("+",lapply(equal,function(x)norm(f(x)))))
   s$matched <- Reduce("+",lapply(matched,function(x)six(f(x))))/8
   b <- do.call(rbind,lapply(names(s),function(n) {
    t <- s[[n]];rownames(t) <- paste("Table 4",n,rownames(t),sep=" | ");t
   }))
   q <- f(cr); v <- q[13:24,,drop=FALSE]/q[1:12,,drop=FALSE]
   c6 <- v[7:12,,drop=FALSE]-v[1:6,,drop=FALSE]
   rownames(c6) <- paste("Table 6",zones,"observed",sep=" | ")
   r <- do.call(rbind,lapply(other,function(x){v <- f(x);v[4,]/v[2,]-v[3,]/v[1,]}))
   rownames(r) <- paste("Results",names(other),sep=" | ")
   V <- rbind(a,b,c6,r)
   stopifnot(all(is.finite(V)),nrow(V)==103L,!anyDuplicated(rownames(V)))
   V
  }
  compute
}

# Intervals use the existing type-7 interpolation and a separate critical value
# for each simultaneous family. Recompute the standard errors from the pooled draws.
precision_sim_limits <- function(draws, point, metadata) {
  stopifnot(nrow(draws)==88L,all(is.finite(draws)),length(point)==88L)
  ses <- apply(draws,1L,sd)
  stopifnot(all(ses>0))
  standardised <- abs((draws-point)/ses)
  crit <- unlist(lapply(list(1:28,29:88),function(idx){
    v <- apply(standardised[idx,,drop=FALSE],2L,max)
    rep(verified_percentile(v,0.95),length(idx))
  }))
  L <- point-ses*crit
  U <- point+ses*crit
  data.frame(metadata,estimate=point,sim_lo=L,sim_hi=U,critical=crit,excludes_zero=L>0|U<0)
}

# The independently tabulated original 1,000 draws must reproduce all 88
# simultaneous intervals in the standard analysis before the new checks proceed.
precision_match_main <- function(reference, root) {
  area <- fread(file.path(root,"changes.csv"))
  area <- area[sample=="reached20" & earlier==1980L & later==1990L &
               outcome %in% c("by15","by18","by20","gain15_20")]
  pair <- fread(file.path(root,"between_zones.csv"))[earlier==1980L & later==1990L]
  pair[,area:=paste(left,"minus",right)]
  keys <- c("area","outcome","est","sim_lo","sim_hi")
  target <- rbind(area[,..keys],pair[,..keys])
  stopifnot(nrow(target)==88L,!anyDuplicated(target[,.(area,outcome)]))
  rank <- match(paste(reference$area,reference$outcome),paste(target$area,target$outcome))
  stopifnot(!anyNA(rank),!anyDuplicated(rank))
  err <- max(abs(reference$estimate-target$est[rank]),
             abs(reference$sim_lo-target$sim_lo[rank]),
             abs(reference$sim_hi-target$sim_hi[rank]))
  stopifnot(is.finite(err),err<1e-8)
  message("All 88 reference intervals matched the original direct estimates.")
}

run_precision <- function(study, root, check_main=FALSE) {
  frame <- study$frame
  area <- precision_areas(study)
  pw <- precision_pointwise(study)
  stopifnot(nrow(frame)==5211L,uniqueN(frame$stratum)==611L)
  base <- matrix(1,nrow(frame),1L)
  point <- as.numeric(area$calculate(base))
  pt <- pw(base)
  sim <- function(draws)precision_sim_limits(draws,point,area$keys)
  bounds <- function(draws)t(apply(draws,1L,verified_percentile,p=c(.025,.975)))
  excludes <- function(limits)limits[,1]>0|limits[,2]<0
  stopifnot(nrow(pt)==103L,!anyDuplicated(rownames(pt)))
  step <- 1000L
  initial <- multipliers(frame,step,20261020L)
  reference <- sim(area$calculate(initial))
  ref_pw <- bounds(pw(initial))
  rm(initial)
  if(check_main)precision_match_main(reference,root)
  focus <- which(reference$area=="South West minus North West" & reference$outcome=="by20")
  stopifnot(length(focus)==1L,identical(as.integer(table(reference$family)),c(28L,60L)))

  series <- function(seeds, include_pointwise, label) {
    N <- length(seeds)
    stopifnot(!anyDuplicated(seeds))
    draws <- matrix(0,88L,N*step)
    sets <- vector("list",N)
    if(include_pointwise){
      individual <- matrix(0,nrow(pt),N*step)
      counts <- integer(nrow(pt))
    }
    for(i in seq_along(seeds)) {
      # Each column carries the same PSU multipliers across both birth cohorts.
      m <- multipliers(frame,step,seeds[i])
      cols <- (i-1L)*step+seq_len(step)
      batch <- area$calculate(m)
      draws[,cols] <- batch
      sets[[i]] <- cbind(seed=seeds[i],sim(batch))
      if(include_pointwise){
        values <- pw(m)
        stopifnot(identical(rownames(values),rownames(pt)))
        individual[,cols] <- values
        counts <- counts+as.integer(excludes(bounds(values)))
      }
      rm(m)
      if(i%%10L==0L)message(label," sets completed ",i," / ",N)
    }
    pooled <- sim(draws)
    ex_count <- Reduce("+",lapply(sets,function(s)as.integer(s$excludes_zero)))
    summary <- data.frame(area$keys,estimate=point,
      original_lower=reference$sim_lo,original_upper=reference$sim_hi,
      diagnostic_draws=step*N,diagnostic_lower=pooled$sim_lo,diagnostic_upper=pooled$sim_hi,
      sets=N,sets_excluding_zero=ex_count,changed=reference$excludes_zero!=pooled$excludes_zero)
    by_set <- do.call(rbind,lapply(sets,function(x)x[focus,,drop=FALSE]))
    result <- list(intervals=summary,focus=by_set)
    if(include_pointwise) {
      lim <- bounds(individual)
      result$pointwise <- data.frame(item=rownames(pt),estimate=pt[,1],
         original_lower=ref_pw[,1],original_upper=ref_pw[,2],diagnostic_draws=step*N,
         diagnostic_lower=lim[,1],diagnostic_upper=lim[,2],sets=N,
         sets_excluding_zero=counts,changed=excludes(ref_pw)!=excludes(lim))
    }
    message(label,": ",sum(summary$changed)," of 88 simultaneous intervals changed inclusion of zero.")
    result
  }

  # These are disjoint sets of seeds. The pilot and original replicates never
  # enter the 100,000-draw calculation. No alternative resample is selected.
  pilot <- series(20261020L+seq_len(20L),FALSE,"Pilot")
  confirm <- series(1000000L+seq_len(100L),TRUE,"Confirmation")
  results <- list(reference_1000=reference,
                  pilot_intervals=pilot$intervals,pilot_SW_NW_by20=pilot$focus,
                  confirmation_intervals=confirm$intervals,confirmation_SW_NW_by20=confirm$focus,
                  displayed_pointwise=confirm$pointwise)
  stopifnot(all(vapply(results,function(x)!anyNA(x),logical(1))),
            identical(unname(vapply(results,nrow,integer(1))),c(88L,88L,20L,88L,100L,103L)))
  dest <- file.path(root,"precision")
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  stopifnot(dir.exists(dest))
  for(k in names(results)) {
    f <- file.path(dest,paste0(k,".csv"))
    tmp <- tempfile(pattern=".precision-",tmpdir=dest)
    write.csv(results[[k]],tmp,row.names=FALSE)
    if(file.exists(f)) {
      same <- isTRUE(all.equal(read.csv(tmp),read.csv(f),tolerance=1e-10))
      unlink(tmp)
      if(!same)stop("Precision output differs from existing file. Select a fresh JBS_OUT directory.")
    } else if(!file.rename(tmp,f))stop("Could not save ",f)
  }
  message("Finished. The six aggregate precision files are in ",dest)
  invisible(results)
}
