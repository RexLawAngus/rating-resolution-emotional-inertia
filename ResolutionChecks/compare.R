if(dir.exists("rlib")) .libPaths("rlib")
library(polycor)
cat(R.version.string, as.character(getNamespaceVersion("polycor")),as.character(getNamespaceVersion("mvtnorm")), "\n",file=stderr())
s <- file("stdin","r")
for(line in readLines(s)) {
 z <- as.numeric(strsplit(line," ",fixed=TRUE)[[1]])
 tab <- matrix(z[-1],nrow=z[1],byrow=TRUE)
 nw <- 0L
 rho <- tryCatch(withCallingHandlers(polycor::polychor(tab, ML=FALSE, std.err=FALSE,maxcor=.995),
 warning=function(w){nw <<- nw+1L;invokeRestart("muffleWarning")}),error=function(e) NA_real_)
 cat(sprintf("%.16g %d\n",rho,nw))
}

