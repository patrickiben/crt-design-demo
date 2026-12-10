# Fixed 57-coordinate, post-hoc held-kernel stress test of the site allocation search.
# Use the primary design inputs and never reselect pools under alternative kernels.
args <- commandArgs(trailingOnly=TRUE)
mode <- match.arg(args[1],c("benchmark","production"))
workers <- if (length(args)>1) as.integer(args[2]) else 2L
own <- getwd()
setwd("../crossover_check")
code <- readLines("run.R")
first <- which(startsWith(code,"pkg <-")); last <- which(startsWith(code,"# Verify the C"))-1L
stopifnot(length(first)==1L,length(last)==1L)
eval(parse(text=code[first:last]))
setwd(own)
Rcpp::sourceCpp("../stronger_designs/search.cpp")
new <- improve_allocations(S$A[,S$CRR_pool],C$G,S$covmat,as.integer(v$strat))
xs <- qr.resid(qr(site_X),new)
A <- cbind(arm,new)
W <- cbind(weights,sweep(xs,2,colSums(xs^2),"/"))
pool2 <- c(pool,list(local=ncol(arm)+seq_len(ncol(new))))
cdf2 <- c(cdf,list(local=seq_len(ncol(new))/ncol(new)))
idx <- seq_len(ncol(new))
stopifnot(all(rowsum(new,v$strat)==rowsum(S$A[,S$CRR_pool],v$strat)),
    all(apply(new,2,S$bal_score)<=apply(S$A[,S$CRR_pool],2,S$bal_score)+1e-10),
    max(abs(colSums(A*W)-1))<1e-11, max(abs(colSums(W)))<1e-11)
masses <- outer(v$dens,v$dens)
K <- list(square=C$G,inverse=masses/C$Dfloor,cube=masses/C$Dfloor^3,
          exponential=masses*exp(-C$Dfloor/10))
kernel <- lapply(K,function(g) {
    diag(g) <- 0
    ex <- A*(g%*%(1-A))+(1-A)*(g%*%A)
    stopifnot(all(ex>0))
    s <- 1-exp(-ex/(.5*rowSums(g)))
    list(g=g,e=1/ex,s=s)
})
# Independent scalar reference for the newly scored allocation under every kernel.
set.seed(730211);eta0 <- b+as.numeric(roots[[1]]%*%rnorm(n))
a <- new[,1]; j <- ncol(arm)+1L
for (k in kernel) {
    el <- check_eta(a,k$g,eta0,k$e[,j],k$s[,j],log(.5),.35)
    y <- eta0+log(.5)*a
    oth <- k$g*outer(a,a,"!=")
    expected <- y+.35*k$s[,j]*(drop(oth%*%y)/rowSums(oth)-y)
    stopifnot(max(abs(el-expected))<1e-11,abs(sum(W[,j]*el)-coef(lm(el~a+factor(v$strat)+b))[["a"]])<1e-11)
}
size <- if (mode=="benchmark") 20L else 200L
B <- if (mode=="benchmark") 3L else 100L
tasks <- expand.grid(field=1:3,K=seq_along(K),batch=seq_len(B))
one <- function(row) {
    f <- row$field;k <- row$K;bb <- row$batch;kg <- kernel[[k]]
    seed <- 731000L+10000L*k+1000L*f+bb;set.seed(seed)
    x <- run_batch(size,A,W,kg$e,kg$s,kg$g,roots[[f]],b,n_orig,n_distinct,pool2,cdf2,.35)
    bias <- attr(x,"bias")
    data.frame(kernel=names(K)[k],field=structures[f],batch=bb,seed=seed,
       design=names(pool2),mse=colMeans(x[,,1,2]),bias=colMeans(bias[,,1,2]))
}
start <- proc.time();ans <- parallel::mclapply(seq_len(nrow(tasks)),
     function(i) one(tasks[i,]),mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(ans,is.data.frame,TRUE)));d <- do.call(rbind,ans)
write.csv(d,paste0(mode,"_batches.csv"),row.names=FALSE)
cat("Batch phase user/system/elapsed\n");print(proc.time()-start)
if (mode=="production") {
    points <- do.call(rbind,lapply(split(d,interaction(d$kernel,d$field,d$design,drop=TRUE)),function(g){
        rr <- sqrt(mean(g$mse));data.frame(g[1,c("kernel","field","design")],rr,mcse_rmse=sd(g$mse)/(2*rr*sqrt(B)),bias=mean(g$bias),mcse_bias=sd(g$bias)/sqrt(B))
    }))
    local <- subset(d,design=="local")
    cc <- merge(subset(d,design %in% names(C$pools)),local,by=c("kernel","field","batch","seed"),suffixes=c("_cluster","_site"))
    grouped <- split(cc,interaction(cc$kernel,cc$field,cc$design_cluster,drop=TRUE))
    crit <- qt(1-.05/(2*length(grouped)),B-1)
    diff <- do.call(rbind,lapply(grouped,function(g){
        z <- g$mse_site-g$mse_cluster;se <- sd(z)/sqrt(B)
        data.frame(g[1,c("kernel","field","design_cluster")],diff=mean(z),mcse=se,
             lower=mean(z)-crit*se,upper=mean(z)+crit*se)
    }))
    stopifnot(nrow(diff)==108,nrow(points)==144)
    write.csv(diff,"paired_differences.csv",row.names=FALSE)
    write.csv(points,"points.csv",row.names=FALSE)
    print(with(diff,table(kernel,field,ifelse(upper<0,"site",ifelse(lower>0,"cluster","unresolved")))))
}
