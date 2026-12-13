root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/registry_core.R'))
out<-file.path(root,'outputs/analysis');scratch<-file.path(root,'work/registry/bootstrap');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
d<-readRDS(file.path(root,'work/registry/primary_data.rds'))
B<-300L;R<-5L
worker<-function(b){
 path<-file.path(scratch,sprintf('bootstrap_%03d.rds',b))
 if(file.exists(path))return(readRDS(path))
 set.seed(2026102500+b);freq<-tabulate(sample.int(nrow(d),nrow(d),replace=TRUE),nbins=nrow(d))
 z<-d[freq>0,];z$freq<-freq[freq>0]
 started<-proc.time()[3]
 rr<-capture_run(function()run_cv(z,repeats=R,seed=20261023,calibrate=TRUE))
 ans<-list(replicate=b,ok=rr$ok,error=rr$error,warnings=rr$warnings,elapsed=unname(proc.time()[3]-started))
 if(rr$ok){ans$performance<-rr$result$mean;ans$contrasts<-contrasts_from(rr$result$mean)}
 saveRDS(ans,path);cat('Bootstrap',b,'ok',rr$ok,'elapsed',ans$elapsed,'\n')
 ans
}
cl<-parallel::makePSOCKcluster(as.integer(Sys.getenv('PM_BOOT_WORKERS','6')),outfile=file.path(root,'work/registry/bootstrap_workers.log'))
parallel::clusterExport(cl,c('root','scratch','d','R'))
parallel::clusterEvalQ(cl,source(file.path(root,'work/registry_core.R')))
parallel::clusterExport(cl,'worker')
result<-parallel::parLapplyLB(cl,seq_len(B),worker);parallel::stopCluster(cl)
saveRDS(result,file.path(root,'work/registry/full_bootstrap.rds'))
ok<-vapply(result,function(x)x$ok,TRUE)
diagnostic<-do.call(rbind,lapply(result,function(x)data.frame(replicate=x$replicate,ok=x$ok,error=x$error,warnings=paste(x$warnings,collapse=' | '),seconds=x$elapsed)))
write.csv(diagnostic,file.path(out,'bootstrap_diagnostics.csv'),row.names=FALSE)
pp<-do.call(rbind,lapply(result[ok],function(x)cbind(replicate=x$replicate,x$performance)))
cc<-do.call(rbind,lapply(result[ok],function(x)cbind(replicate=x$replicate,x$contrasts)))
write.csv(pp,file.path(out,'bootstrap_performance.csv'),row.names=FALSE);write.csv(cc,file.path(out,'bootstrap_contrasts.csv'),row.names=FALSE)
point<-read.csv(file.path(out,'primary_contrasts.csv'));interval<-list()
for(i in seq_len(nrow(point))){
 p<-point[i,];q<-cc[cc$landmark==p$landmark&cc$reference==p$reference&cc$destination==p$destination,]
 for(metric in c('Brier_improvement','AUC_improvement')){
  vals<-q[[metric]];vals<-vals[is.finite(vals)]
  if(!length(vals))next
  interval[[length(interval)+1]]<-data.frame(landmark=p$landmark,reference=p$reference,destination=p$destination,metric=metric,estimate=p[[metric]],lower95=unname(quantile(vals,.025)),upper95=unname(quantile(vals,.975)),bootstrap_mean=mean(vals),successful=length(vals))
 }
}
write.csv(do.call(rbind,interval),file.path(out,'full_refit_intervals.csv'),row.names=FALSE)
cat('BOOTSTRAP COMPLETE:',sum(ok),'of',B,'\n');print(do.call(rbind,interval))
