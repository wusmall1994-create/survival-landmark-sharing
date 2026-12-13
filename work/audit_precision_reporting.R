root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/reliability_core.R'))
out<-file.path(root,'outputs/presentation');dir.create(out,recursive=TRUE,showWarnings=FALSE)
cells<-read.csv(file.path(root,'outputs/reliability/precision_simulation_design.csv'))
rows<-list();audit<-list()
for(ci in 1:7){mods<-c('F0_R','L0_R',if(ci==7)'C3_R');n<-cells$planned_repetitions[ci]
 for(m in mods)rows[[length(rows)+1]]<-data.frame(cell=ci,model=m,training_datasets=n,model_pipeline_attempts=n,prediction_requests=n*nrow(emp),fit_errors=0L,fallback_requests=0L,affected_datasets=0L)
 for(r in seq_len(n)){
  old<-readRDS(file.path(root,'work/reliability/precision',sprintf('%02d_%05d.rds',ci,r)))
  if(old$errors==0)next
  stopifnot(ci==7)
  set.seed(2026400000+ci*100000+r);z<-emp[sample.int(nrow(emp),cells$ntrain[ci],replace=TRUE),c('age','sex','year','hist','stage')];z$freq<-1L;z$id<-seq_len(nrow(z))
  fixed<-0.025*(z$age-74)+.18*(z$sex=='Male')-.015*(z$year-2009)
  hb<-c('9052'=0,'9050'=.15,'9051'=1,'9053'=.65)[as.character(z$hist)];sb<-c(Localized=0,Regional=.3,Distant=.65,Unknown=.35)[as.character(z$stage)]
  hz<-exp(outer(fixed,rep(1,72))+outer(hb,ifelse(1:72<=36,1,-.8))+outer(sb,ifelse(1:72<=36,1,-.3)))*rep(rep(c(.065,.045,.035,.030,.025,.020),each=12),each=nrow(z))
  res<-rexp(nrow(z));et<-rep(Inf,nrow(z));for(j in 1:72){ix<-is.infinite(et)&res<=hz[,j];et[ix]<-j-1+res[ix]/hz[ix,j];res<-res-hz[,j]}
  ct<-rexp(nrow(z),.0015);z$time<-pmin(et,ct,72);z$event<-as.integer(et<=ct&et<=72)
  b<-make_basis(z);tr<-z[z$time>36,];tr$t<-pmin(tr$time-36,36);tr$e<-as.integer(tr$event==1&tr$time-36<=36)
  fl<-sample(rep(1:3,length.out=nrow(z)));ll<-sample(rep(1:3,length.out=nrow(tr)))
  fs<-list(F0_R=safe_fit(function()fit_pe(z,'TV',0,72,TRUE,b,fl)),L0_R=safe_fit(function()fit_pe(tr,'TV',36,72,TRUE,b,ll)),C3_R=safe_fit(function()ridge_cox(tr,b,ll)))
  km<-km_target(z,36,36);pr<-lapply(names(fs),function(m)prediction_or_km(fs[[m]],function(f)if(m=='C3_R')predict_rc(f,emp)else predict_pe(f,emp,36,36),nrow(emp),km));names(pr)<-names(fs)
  stopifnot(sum(vapply(fs,function(x)nzchar(x$error),TRUE))==old$errors,max(abs(sapply(pr,`[[`,'p')-old$predictions))<1e-8)
  for(m in mods){j<-which(vapply(rows,function(q)q$cell==ci&&q$model==m,TRUE));rows[[j]]$fit_errors<-rows[[j]]$fit_errors+nzchar(fs[[m]]$error);nb<-sum(pr[[m]]$bad);rows[[j]]$fallback_requests<-rows[[j]]$fallback_requests+nb;rows[[j]]$affected_datasets<-rows[[j]]$affected_datasets+(nb>0)
   audit[[length(audit)+1]]<-data.frame(cell=ci,replicate=r,model=m,error=fs[[m]]$error,warnings=fs[[m]]$warnings,fallback_requests=nb)
  }
 }
}
ans<-do.call(rbind,rows);ans$error_fraction<-ans$fit_errors/ans$model_pipeline_attempts;ans$fallback_fraction<-ans$fallback_requests/ans$prediction_requests;ans$affected_dataset_fraction<-ans$affected_datasets/ans$training_datasets
write.csv(ans,file.path(out,'precision_failure_denominators.csv'),row.names=FALSE);write.csv(do.call(rbind,audit),file.path(out,'precision_failed_dataset_replay.csv'),row.names=FALSE)
writeLines(c('Model pipeline attempts include training-only tuning, not each optimizer call within tuning. Prediction requests are complete empirical-support rows per fitted pipeline.','Only the saved error-containing training datasets were numerically replayed; all predictions matched their checkpoints within1e-8. No datasets are removed and no strategy rankings are recomputed.','For regularized paths, null-space rejection is disabled and finite converged path coefficients are required. Successful non-error checkpoints have finite stored predictions; full-failure fallback counts are verified in the replay, rather than inferred by allocating aggregate errors.','Counts describe the existing5850-dataset experiment, not new precision simulations.'),file.path(out,'precision_failure_audit_contract.txt'))
cat('PRECISION FAILURE REPORTING COMPLETE\n')
