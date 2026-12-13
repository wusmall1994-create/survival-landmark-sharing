root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);out<-file.path(root,'outputs/presentation');dir.create(out,recursive=TRUE,showWarnings=FALSE)
ci<-read.csv(file.path(root,'outputs/reliability/coverage_intervals.csv'));co<-read.csv(file.path(root,'outputs/reliability/coverage_summary.csv'))
co$width_q25<-co$width_q75<-co$width_min<-co$width_max<-NA_real_
for(i in seq_len(nrow(co))){q<-ci[ci$amplitude==co$amplitude[i]&ci$method==co$method[i],];w<-q$upper-q$lower;co[i,c('width_q25','width_q75','width_min','width_max')]<-c(quantile(w,.25),quantile(w,.75),min(w),max(w))}
write.csv(co,file.path(out,'coverage_efficiency.csv'),row.names=FALSE)
old<-read.csv(file.path(root,'outputs/mechanism/S7_interval_audit.csv'));affected<-old[old$outside,];write.csv(affected,file.path(out,'displaced_calibration_entries.csv'),row.names=FALSE)
paired<-read.csv(file.path(root,'outputs/focus/paired_interval_method_comparison.csv'));paired<-paired[paired$method=='Percentile'&paired$destination%in%c('F0','L0'),]
write.csv(paired,file.path(out,'paired_resampling_displacement.csv'),row.names=FALSE)
stopifnot(nrow(affected)==12,all(grepl('CITL|calibration',affected$metric)),nrow(paired)==6)
source(file.path(root,'work/reliability_core.R'))
for(e in parse(file.path(root,'work/reliability_temporal.R')))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])=='bundle')eval(e)
d<-bundle[bundle$year<=2014,];d$freq<-1L;basis<-make_basis(d);tr<-d[d$time>36,];tr$t<-pmin(tr$time-36,36);tr$e<-as.integer(tr$event==1&tr$time-36<=36)
v<-bundle[bundle$year>=2015&bundle$year<=2017&bundle$time>36,];v$freq<-1L
pred<-readRDS(file.path(root,'work/reliability/temporal_predictions.rds'))[['Full T3']]
ans<-list()
for(m in c('F0','L0')){f<-if(m=='F0')fit_pe(d,'TV',0,72,FALSE,basis)else fit_pe(tr,'TV',36,72,FALSE,basis)
 j<-which(which(f$tf$keep)==11);beta<-as.numeric(f$beta[j,1]/f$tf$scale[j]);pr<-predict_pe(f,v,36,36)
 stopifnot(!any(pr$bad),max(abs(pr$p-pred[[m]][match(v$id,pred$id)]))<1e-8)
 ans[[m]]<-data.frame(model=m,coefficient=beta,hazard_ratio_per_year=exp(beta),relative_hazard_2015_vs_2014=exp(beta),relative_hazard_2017_vs_2014=exp(3*beta),prediction_replay_max_error=max(abs(pr$p-pred[[m]][match(v$id,pred$id)])))
}
write.csv(do.call(rbind,ans),file.path(out,'diagnosis_year_coefficients.csv'),row.names=FALSE)
prof<-list();datasets<-list(Development=d,Development_Y1=d[d$time>12,],Development_Y2=d[d$time>24,],Development_Y3=d[d$time>36,],T1=bundle[bundle$year>=2018&bundle$year<=2019&bundle$time>12,],T2=bundle[bundle$year==2018&bundle$time>24,],T3=v)
for(n in names(datasets)){z<-datasets[[n]];lm<-if(n=='Development')0 else if(grepl('Y1|T1',n))12 else if(grepl('Y2|T2',n))24 else 36
 rec<-data.frame(dataset=n,landmark_month=lm,n=nrow(z),age_median=median(z$age),age_q25=unname(quantile(z$age,.25)),age_q75=unname(quantile(z$age,.75)),male=sum(z$sex=='Male'),year_min=min(z$year),year_max=max(z$year),year_median=median(z$year),events_36=sum(z$event==1&z$time-lm<=36),survivors_36=sum(z$time-lm>=36),early_censoring=sum(!z$event&z$time-lm<36))
 for(h in c('9050','9051','9052','9053'))rec[[paste0('hist_',h)]]<-sum(z$hist==h)
 for(st in c('Localized','Regional','Distant','Unknown'))rec[[paste0('stage_',st)]]<-sum(z$stage==st)
 for(col in c('age','sex','year','hist','stage'))rec[[paste0('missing_',col)]]<-sum(is.na(z[[col]]))
 prof[[n]]<-rec
}
write.csv(do.call(rbind,prof),file.path(out,'cohort_descriptive_profiles.csv'),row.names=FALSE)
writeLines(c('Reporting summaries use existing scores, resamples and data windows only. No additional model family, mechanism, equivalence margin or selection threshold.','Year coefficients are extracted from the same full F0/L0 fits; T3 predictions reproduce stored results within1e-8. The linear year effect is an association and its extrapolation is not a causal treatment-era effect.','Calibration displacement identifies the12 affected entries among93 estimable original-strategy entries; matched L0 full-refit bootstrapping evaluated Brier, not calibration.','Paired shifts are bootstrap mean minus observed point, not identified population bias. Frequency/duplication checks and smaller distinct sample counts do not identify the cause of the shift.','Coverage width summaries describe the same two mechanisms,N2500,unpenalized year3 task. Coverage and efficiency remain conditional on the tested algorithms including their fallback.'),file.path(out,'reporting_summary_contract.txt'))
cat('REPORTING SUMMARIES COMPLETE\n')
