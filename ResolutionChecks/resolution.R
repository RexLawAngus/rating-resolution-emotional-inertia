# Base R. Rscript resolution.R input.csv [output.csv]
args <- commandArgs(TRUE)
x <- read.csv(if(args[1]=="-") file("stdin") else args[1],colClasses="character",na.strings=character(),fileEncoding="UTF-8-BOM")
stopifnot(all(c("id","item","day","beep","rating") %in% names(x)),all(nzchar(trimws(x$id))),all(nzchar(trimws(x$item))))
for(k in intersect(names(x),c("day","beep","rating","hour"))){
  v <- as.numeric(x[[k]])
  stopifnot(all(is.finite(v)|trimws(x[[k]])==""))
  x[[k]] <- v
}
if(!"hour" %in% names(x)) x$hour <- x$beep
stopifnot(all(x$day==floor(x$day)),all(x$beep==floor(x$beep)),all(is.na(x$rating)|x$rating>=0 & x$rating<=100),
          !anyDuplicated(x[c("id","item","day","beep")]))
x$mid <- ave(x$day,x$id,FUN=function(v) mean(range(v)))
x <- x[order(x$id,x$item,x$day,x$beep),]
scores <- function(a,b) {
  vapply(c(0,5,9,-5,-9),function(k){
    code <- function(v) if(k==0) v else if(k>0) floor((k-1)*v/100+.5) else pmin(-k-1,floor(-k*v/100))
    u <- code(a)
    v <- code(b)
    if(diff(range(u)) && diff(range(v))) cor(u,v) else NA_real_
  },0)
}
record <- function(g){
  i <- which(diff(g$day)==0 & diff(g$beep)==1 & diff(g$hour)>0 & diff(g$hour)<24 & is.finite(diff(g$rating)))
  if(length(i)<20) return(NULL)
  first <- g$day[i]<=g$mid[1]
  both <- min(sum(first),sum(!first))>=8
  calc <- function(j) scores(g$rating[j],g$rating[j+1])
  c(length(i),both,calc(i),if(both) c(calc(i[first]),calc(i[!first])) else rep(NA,10))
}
groups <- split(seq_len(nrow(x)),list(match(x$id,unique(x$id)),match(x$item,unique(x$item))),drop=TRUE)
z <- lapply(groups,function(i) record(x[i,]))
items <- vapply(groups,function(i) x$item[i[1]],"")[lengths(z)>0]
z <- do.call(rbind,z)
if(is.null(z)) stop("No record has 20 valid prompt pairs")
rules <- c("raw","anchor5","anchor9","equal5","equal9")
audit <- function(half,label,m){
  use <- !half | z[,2]==1
  a <- z[use,2+5*half+m,drop=FALSE]
  b <- if(half) z[use,12+m,drop=FALSE] else a
  ok <- is.finite(a)&is.finite(b)
  common <- which(rowSums(ok)==length(m))
  ij <- matrix(integer(),2,0)
  for(i in split(common,items[use][common])) if(length(i)>1) ij <- cbind(ij,combn(i,2))
  diffrow <- function(v) v[ij[1,],,drop=FALSE]-v[ij[2,],,drop=FALSE]
  start <- diffrow(a)
  end <- diffrow(b)
  ties <- abs(start)<1e-10
  keep <- if(half) rowSums(ties)==0 else !ties[,1]
  gap <- findInterval(abs(start[,1]),c(.05,.10,.20))
  flip <- abs(end)>=1e-10 & end*(if(half) start else start[,1])<0
  do.call(rbind,lapply(seq_along(m),function(k){
    retained <- ok[,k]
    raw <- a[ok[,1],1]
    f <- keep & flip[,k]
    data.frame(part=if(half)"halves" else "full",match=label,rule=rules[m[k]],records=sum(use),
      promptPairs=sum(z[use,1]),raw=length(raw),kept=sum(retained),loss=1-sum(retained)/length(raw),
      change=if(!half) mean(a[retained,k]-a[retained,1]) else NA,
      composition=if(!half) mean(a[retained,1])-mean(raw) else NA,
      common=length(common),before=length(keep),firstTies=sum(ties[,k]),excluded=sum(!keep),
      pairs=sum(keep),ties=sum(keep & abs(end[,k])<1e-10),flips=sum(f),rate=sum(f)/sum(keep),
      added=if(half) sum(f & !flip[,1]) else NA,removed=if(half) sum(keep & flip[,1] & !f) else NA,
      as.list(setNames(sapply(0:3,function(j) paste0(sum(f & gap==j),"/",sum(keep & gap==j))),paste0("bin",0:3))))
  }))
}
out <- do.call(rbind,lapply(c(FALSE,TRUE),function(h) rbind(audit(h,"anchor",1:3),audit(h,"equal",c(1,4,5)),audit(h,"all",1:5))))
write.csv(out,if(length(args)>1) args[2] else "",row.names=FALSE,na="")
