suppressPackageStartupMessages(library(harmonyEMA))
RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1)
checks<-list()
for(covariates in 1:2) {
  set.seed(7);x<-matrix(rnorm(600*12),600,12)
  meta<-data.frame(batch=rep(letters[1:3],200),site=rep(letters[4:5],300))
  set.seed(1)
  fit<-RunHarmony(x,meta,names(meta)[seq_len(covariates)],nclust=8,
    ncores=1,max_iter=4,early_stop=TRUE,return_object=TRUE,verbose=FALSE)
  stopifnot(all(is.finite(fit$getZcorr())),all(is.finite(fit$R)),min(fit$R)>=0,
    max(abs(colSums(fit$R)-1))<1e-5,
    length(fit$objective_kmeans)==sum(fit$kmeans_rounds)+1,
    all(fit$kmeans_rounds>=1 & fit$kmeans_rounds<=4),
    abs(fit$adaptive_passes-sum(fit$kmeans_rounds))<1e-6,
    fit$adaptive_last_rate>0,fit$adaptive_last_rate<1)
  checks[[paste0('covariates_',covariates)]]<-list(passed=TRUE,outer=length(fit$kmeans_rounds),
    epochs=as.integer(fit$kmeans_rounds),max_R_sum_error=max(abs(colSums(fit$R)-1)))
}
# Exercise the early-stop branch explicitly with loose TEST-ONLY tolerances.
set.seed(1)
fit<-RunHarmony(x,meta,'batch',nclust=8,ncores=1,max_iter=2,early_stop=FALSE,
  return_object=TRUE,verbose=FALSE,
  .options=harmony_options(epsilon.cluster=1e3,max.iter.cluster=4))
stopifnot(all(fit$kmeans_rounds==2),all(fit$adaptive_inner_stopped==1))
checks$inner_stop_branch<-list(passed=TRUE,test_only_epsilon=1e3,epochs=as.integer(fit$kmeans_rounds))
# Disabling the inner rule must restore the exact requested budget.
set.seed(1)
fit<-RunHarmony(x,meta,'batch',nclust=8,ncores=1,max_iter=2,early_stop=FALSE,
  return_object=TRUE,verbose=FALSE,
  .options=harmony_options(epsilon.cluster=-Inf,max.iter.cluster=4))
stopifnot(all(fit$kmeans_rounds==4),all(fit$adaptive_inner_stopped==0))
checks$disabled_inner_stop<-TRUE
# A deliberately unsupported center must be revived; a rare-cell count alone
# is never used as the recovery trigger in real data.
set.seed(9);dead_x<-matrix(rnorm(600*12,sd=.02),600,12);dead_x[,1]<-dead_x[,1]+10
set.seed(1)
dead<-RunHarmony(dead_x,meta,'batch',sigma=.01,nclust=8,ncores=1,max_iter=0,
  return_object=TRUE,verbose=FALSE,.options=harmony_options(epsilon.cluster=-Inf))
y<-dead$Y;y[,1]<- -colMeans(dead_x)/sqrt(sum(colMeans(dead_x)^2));dead$Y<-y
stopifnot(dead$cluster_cpp()==0,dead$adaptive_revived>=1,
  all(is.finite(dead$R)),max(abs(colSums(dead$R)-1))<1e-5)
checks$unsupported_center_revival<-list(passed=TRUE,revived=dead$adaptive_revived)

print(checks)
