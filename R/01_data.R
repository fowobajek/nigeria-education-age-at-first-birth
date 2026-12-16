# Rebuild the study from six IR and six HR recodes. No identifiers in published outputs.
suppressPackageStartupMessages({
 library(haven); library(data.table); library(survival); library(nnet); library(rstpm2)
})
setDTthreads(1L)
years <- c(1990L,2003L,2008L,2013L,2018L,2024L)
zones <- c("North Central","North East","North West","South East","South South","South West")
states90 <- c(Abuja="North Central",Benue="North Central",Kwara="North Central",
 Niger="North Central",Plateau="North Central",Bauchi="North East",Borno="North East",
 Gongola="North East",Kaduna="North West",Kano="North West",Katsina="North West",
 Sokoto="North West",Anambra="South East",Imo="South East","Akwa Ibom"="South South",
 Bendel="South South","Cross River"="South South",Rivers="South South",
 Lagos="South West",Ogun="South West",Ondo="South West",Oyo="South West")
lab <- function(v) trimws(as.character(haven::as_factor(v)))
read_round <- function(y) {
 read_rec <- function(rc,cols) {
  path <- list.files(file.path(dhs,as.character(y)),pattern=paste0("^NG",rc,".*\\.SAV$"),
                     ignore.case=TRUE,full.names=TRUE,recursive=TRUE)
  stopifnot(length(path)==1L)
  ref <- expected[year==y & toupper(file)==toupper(basename(path))]
  stopifnot(nrow(ref)==1L, unname(tools::md5sum(path))==ref$md5)
  a <- read_sav(path,col_select=tidyselect::any_of(c(toupper(cols),cols)))
  names(a) <- tolower(names(a)); a
 }
 r <- read_rec("IR",c("v005","v008","v010","v011","v021","v022","v024","v025",
                      "v106","v133","v130","v201","v211","v511","sstate"))
 h <- read_rec("HR",c("hv021","hv022","hv025","shstate"))
 make_frame <- function(x,pre,sv) {
  getv <- function(k) as.numeric(x[[paste0(pre,k)]])
  f <- data.table(year=y,psu=y*100000+getv("021"),code=getv("022"),res=getv("025"))
  if(y %in% c(1990,2008,2013)) f[,state:=as.numeric(x[[sv]])]
  stopifnot(!anyNA(f$psu),all(f$psu>y*1e5 & f$psu<(y+1)*1e5))
  if(y==1990) stopifnot(f[code%in%c(40,41),all(state==9 & res==2)],
                         f[code%in%c(80,91),all(state==15 & res==1)])
  if(y==2013) stopifnot(f[code==59,all(state==300 & res==2)], f[code==60,all(state==300 & res==1)])
  if(y==2008) {
   stopifnot(!anyNA(f$state),uniqueN(f$state)==37L,all(f$res %in% 1:2))
   f[,raw:=paste(state,res,sep="-")]
  } else {stopifnot(!anyNA(f$code)); f[,raw:=as.character(code)]}
  f <- unique(f[,.(year,psu,raw)])
  stopifnot(!anyDuplicated(f$psu))
  f
 }
 fr <- make_frame(h,"hv","shstate"); fi <- make_frame(r,"v","sstate")
 stopifnot(fsetequal(fr,fi))
 if(y==2008) stopifnot(nrow(fr)==886L,uniqueN(fr$raw)==74L)
 v <- function(col) as.numeric(r[[paste0("v",col)]])
 relig <- tolower(lab(r$v130))
 religion <- ifelse(grepl("islam|muslim|moslem",relig),"Muslim",
               ifelse(grepl("catholic|protestant|christian|pentecost|evangel|anglican|methodist",relig),
                      "Christian",ifelse(is.na(r$v130),NA_character_,"Other/none")))
 z <- if(y==1990) unname(states90[lab(r$sstate)]) else tools::toTitleCase(tolower(lab(r$v024)))
 stopifnot(all(z %in% zones))
 d <- data.table(year=y,psu=y*1e5+v("021"),wt=v("005")/1e6,
                 byear=ifelse(v("010")<100,1900+v("010"),v("010")),
                 age=(v("008")-v("011"))/12,had=as.integer(v("201")>0),
                 fb=(v("211")-v("011"))/12,medu=v("106"),
                 edyrs=ifelse(v("133")>30,NA_real_,v("133")),unionage=v("511"),
                 urban=as.integer(v("025")==1),religion=religion,zone=z)
 d[,birth:=ifelse(had==1L,fb,age)]
 d[,dec:=10L*floor(byear/10)]
 d[,sec:=as.integer(edyrs>=7 | medu>=2)]
 d[,union18:=as.integer(!is.na(unionage) & unionage>0 & unionage<18)]
 d[,t_fb:=pmax(10.01,birth)]
 d[,event:=as.integer(had==1L & t_fb<=30)]
 d[,time:=pmin(t_fb,30)-10]
 stopifnot(!anyNA(d[,.(wt,age,dec,birth,psu,zone,had,urban)]),all(d$wt>0),
           all(d$birth<=d$age),all(d$medu %in% 0:3),all(d$age>=15 & d$age<50))
 d[,fb:=NULL] # retain first-birth or censoring age in 'birth'
 list(women=d,frame=fr)
}
build <- function(){
 source_data <- lapply(years,read_round)
 x <- rbindlist(lapply(source_data,"[[","women"))
 frame <- rbindlist(lapply(source_data,"[[","frame"))
 # Only geographically linked collapses of singleton *variance* strata.
 # 1990 same state and residence. 2013 same state, both residences.
 sn <- frame[,.N,by=.(year,raw)][N==1]
 stopifnot(setequal(paste(sn$year,sn$raw),c("1990 41","1990 80","1990 91","2013 60")))
 frame[,pool:=raw]
 frame[year==1990 & raw=="41",pool:="40"]
 frame[year==1990 & raw=="91",pool:="80"]
 frame[year==2013 & raw=="60",pool:="59"]
 frame[,stratum:=paste(year,pool,sep=":")]
 setorder(frame,year,stratum,psu)
 frame[,idx:=.I]
 x[,idx:=match(psu,frame$psu)]
 x[,target:=dec %in% c(1950,1990)]
 x[,ok:=dec %in% seq(1940,2000,10) & !is.na(sec) & !is.na(religion)]
 x[,zone:=factor(zone,levels=zones)]
 x[,religion:=factor(religion,levels=c("Christian","Muslim","Other/none"))]
 x[,A:=as.integer(dec==1990)]
 frame[,eligible:=psu %in% x[target & ok,psu]]
 frame[,nh:=.N,by=stratum]
 stopifnot(!anyNA(x$idx),!anyDuplicated(frame$psu),min(frame$nh)>=2,nrow(frame)==5211L,
           sum(frame$eligible)==5131L,uniqueN(frame$stratum)==611L,
           nrow(x)==169605L,sum(x$ok)==169223L,sum(x$target)==48355L,sum(x$ok & x$target)==48275L)
 list(x=x,frame=frame,d=as.data.frame(x[target & ok]))
}
# Common random numbers across all fits, horizons and subgroup comparisons.
# Rao-Wu first-stage with-replacement approximation, n_h-1 draws per variance stratum.
multipliers <- function(frame,B,seed) {
 RNGkind("L'Ecuyer-CMRG","Inversion","Rejection"); set.seed(seed)
 mult <- matrix(0,nrow(frame),B)
 groups <- split(frame$idx,frame$stratum)
 for(ii in groups){
  n <- length(ii); stopifnot(n>=2L)
  k <- sample.int(n,(n-1L)*B,replace=TRUE) + rep((0:(B-1L))*n,each=n-1L)
  v <- matrix(tabulate(k,nbins=n*B),nrow=n)*n/(n-1L)
  stopifnot(max(abs(colSums(v)-n))<1e-8)
  mult[ii,] <- v
 }
 stopifnot(max(abs(colSums(mult)-nrow(frame)))<1e-8)
 mult
}
