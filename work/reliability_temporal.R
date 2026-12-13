root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/mechanism_core.R'))
out<-file.path(root,'outputs/reliability');bundle<-readRDS(file.path(root,'work/analysis_data.rds'))$d;d<-bundle[bundle$year<=2014,];d$freq<-1L
for(e in parse(file.path(root,'work/focus_temporal.R')))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%c('score','censor_eval'))eval(e)
models<-c('KM','FPH','F0','L0','F0_R','FS_R');tasks<-data.frame(task=c('T1','T2','T3'),landmark=1:3,first=c(2018,2018,2015),last=c(2019,2018,2017));original_features<-features
perf<-boot<-diagnostics<-risks<-list();allp<-list();basis<-make_basis(d)
for(variant in c('Full','No stage','No year','No stage or year')){
 features<-function(d,basis){x<-original_features(d,basis);if(grepl('stage',variant,fixed=TRUE))x[,9:11]<-0;if(grepl('year',variant,fixed=TRUE))x[,5]<-0;x}
 set.seed(2026102001);inner<-sample(rep(1:3,length.out=nrow(d)))
 gf<-list(FPH=safe_fit(function()fit_pe(d,'PH',0,72,FALSE,basis)),F0=safe_fit(function()fit_pe(d,'TV',0,72,FALSE,basis)),F0_R=safe_fit(function()fit_pe(d,'TV',0,72,TRUE,basis,inner)),FS_R=safe_fit(function()fit_pe(d,'SM',0,72,TRUE,basis,inner)))
 for(j in 1:3){g<-tasks[j,];s<-g$landmark*12;tr<-d[d$time>s,];v<-bundle[bundle$year>=g$first&bundle$year<=g$last&bundle$time>s,];v$freq<-1L;v$t<-pmin(v$time-s,36);v$e<-as.integer(v$event==1&v$time-s<=36);km<-km_target(d,s,36)
  fs<-c(gf,list(L0=safe_fit(function()fit_pe(tr,'TV',s,s+36,FALSE,basis))));q<-data.frame(id=v$id,year=v$year,t=v$t,e=v$e,freq=1,KM=km)
  for(m in names(fs)){ff<-fs[[m]];pr<-prediction_or_km(ff,function(f)predict_pe(f,v,s,36),nrow(v),km);q[[m]]<-pr$p;diagnostics[[length(diagnostics)+1]]<-data.frame(variant=variant,task=g$task,model=m,error=ff$error,warnings=ff$warnings,fallback=sum(pr$bad))}
  q$w<-censor_eval(q)$w;ss<-score(q);ss$variant<-variant;ss$task<-g$task;perf[[length(perf)+1]]<-ss;allp[[paste(variant,g$task)]]<-q
  if(variant=='Full')risks[[g$task]]<-data.frame(task=g$task,first=g$first,last=g$last,landmark=g$landmark,n=nrow(v),events=sum(v$e),survivors=sum(v$t>=36&!v$e),early_censoring=sum(v$t<36&!v$e),min_G=censor_eval(q)$min_G)
  set.seed(2026102201+j);for(b in 1:1000){ix<-unlist(lapply(split(seq_len(nrow(q)),q$year),function(ix)sample(ix,length(ix),replace=TRUE)));z<-q[ix,];z$w<-censor_eval(z)$w;sc<-score(z);sc$variant<-variant;sc$task<-g$task;sc$replicate<-b;boot[[length(boot)+1]]<-sc}
  cat(variant,g$task,nrow(v),'complete\n')
 }
}
pp<-do.call(rbind,perf);bb<-do.call(rbind,boot);write.csv(pp,file.path(out,'temporal_extended_performance.csv'),row.names=FALSE);write.csv(bb,file.path(out,'temporal_extended_bootstrap.csv'),row.names=FALSE);write.csv(do.call(rbind,risks),file.path(out,'temporal_extended_risksets.csv'),row.names=FALSE);write.csv(do.call(rbind,diagnostics),file.path(out,'temporal_extended_diagnostics.csv'),row.names=FALSE);saveRDS(allp,file.path(root,'work/reliability/temporal_predictions.rds'))
ci<-cc<-list();for(v in unique(pp$variant))for(t in tasks$task){for(m in models)for(metric in c('Brier','slope','CITL')){z<-bb[bb$variant==v&bb$task==t&bb$model==m,metric];z<-z[is.finite(z)];if(!length(z))next;pt<-pp[pp$variant==v&pp$task==t&pp$model==m,metric];ci[[length(ci)+1]]<-data.frame(variant=v,task=t,model=m,metric=metric,estimate=pt,lower=quantile(z,.025),upper=quantile(z,.975))}
 for(ab in list(c('F0','L0'),c('KM','F0'),c('F0_R','FS_R'))){x<-bb[bb$variant==v&bb$task==t&bb$model==ab[1],];y<-bb[bb$variant==v&bb$task==t&bb$model==ab[2],];dif<-x$Brier-y$Brier[match(x$replicate,y$replicate)];pt<-pp$Brier[pp$variant==v&pp$task==t&pp$model==ab[1]]-pp$Brier[pp$variant==v&pp$task==t&pp$model==ab[2]];cc[[length(cc)+1]]<-data.frame(variant=v,task=t,reference=ab[1],destination=ab[2],estimate=pt,lower=quantile(dif,.025),upper=quantile(dif,.975))}}
write.csv(do.call(rbind,ci),file.path(out,'temporal_extended_intervals.csv'),row.names=FALSE);write.csv(do.call(rbind,cc),file.path(out,'temporal_extended_contrasts.csv'),row.names=FALSE);cat('EXTENDED TEMPORAL EVALUATION COMPLETE\n')
