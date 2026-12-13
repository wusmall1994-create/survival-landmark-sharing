root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/registry_core.R'))
out<-file.path(root,'outputs/analysis');dir.create(out,recursive=TRUE,showWarnings=FALSE)
scratch<-file.path(root,'work/registry');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
bundle<-readRDS(file.path(root,'work/analysis_data.rds'))
d<-bundle$common;d$freq<-1L;extended<-bundle$d[bundle$d$year<=2017,];extended$freq<-1L
stopifnot(nrow(d)==7337,!anyDuplicated(d$id),!anyNA(d[,c('age','sex','year','hist','stage','time','event')]))
saveRDS(d,file.path(scratch,'primary_data.rds'));saveRDS(extended,file.path(scratch,'extended_data.rds'))
writeLines(c('Exploratory strategy-comparison amendment, set before new analyses.',
'Primary cohort retained: diagnoses 2004–2014; extended sensitivity 2004–2017 with administrative follow-up through 2023-12-31.',
'Patient grouping is enforced in every split, including all bootstrap multiplicities; no geographic identifier exported.',
'KM: training-fold landmark Kaplan–Meier horizon survival. C0/C1/C2/C3 retain baseline variables; FPH shares F0 annual baseline and predictor functions but has constant effects.',
'All Cox models use Breslow ties for consistent frequency-weighted patient bootstrap. F0 histology/stage phases remain 0–1,1–2,2–6 years.',
'Primary estimator: mean performance over 5 repetitions of 5-fold patient cross-validation, seeds 20261023+100*r.',
'Full training bootstrap: 300 samples of diagnosis-cohort patients, multinomial multiplicities, all copies grouped in the same fold; repeat same 5x5 procedure and refit all models and censoring weights.',
'Percentile 95% intervals address same paired mean-performance estimator. Repeats/folds are not treated as independent observations; no equivalence claim.',
'Additional five CV repetitions assess split stability. Conditional censoring-weight sensitivity uses a training-fold Cox censoring model.',
'Calibration uses repeat 1 held-out predictions, weighted complementary log-log natural spline df3, restricted to 5th–95th percentile support; grouped weighted estimates and 300 conditional prediction resamples for graphical uncertainty.',
'Individual differences use each patient’s mean OOF probability over 5 repetitions, C3 minus F0. Absolute-difference thresholds 0.05 and0.10 are descriptive, not clinical thresholds.',
'Prespecified descriptive groups: sex, age<65/65–74/75+, histology, stage; no outcome-selected subgroup search.',
'Simulation decision after empirical QA; balanced mechanisms must include misspecified F0 and situations favorable to C3.'),file.path(out,'analysis_contract.txt'))
cat('Benchmark start\n');print(system.time(test<-capture_run(function()run_cv(d,repeats=1,keep=TRUE))));stopifnot(test$ok)
saveRDS(test,file.path(scratch,'benchmark.rds'));cat('Benchmark warnings:',paste(test$warnings,collapse=' | '),'\n')
main<-capture_run(function()run_cv(d,repeats=5,keep=TRUE));stopifnot(main$ok)
saveRDS(main,file.path(scratch,'primary_results.rds'))
write.csv(main$result$mean,file.path(out,'primary_performance.csv'),row.names=FALSE)
write.csv(main$result$by_repeat,file.path(out,'performance_by_repeat.csv'),row.names=FALSE)
write.csv(contrasts_from(main$result$mean),file.path(out,'primary_contrasts.csv'),row.names=FALSE)
cat('PRIMARY COMPLETE\n')
ext<-capture_run(function()run_cv(extended,repeats=5,keep=FALSE));stopifnot(ext$ok)
saveRDS(ext,file.path(scratch,'extended_results.rds'));write.csv(ext$result$mean,file.path(out,'extended_performance.csv'),row.names=FALSE)
cat('EXTENDED COMPLETE N=',nrow(extended),'\n')
tem<-capture_run(function()run_fold(d[d$year<=2009,],d[d$year>=2010,],detail=TRUE));stopifnot(tem$ok)
write.csv(score_predictions(tem$result),file.path(out,'temporal_performance.csv'),row.names=FALSE)
extra<-capture_run(function()run_cv(d,repeats=5,seed=20261523));stopifnot(extra$ok)
write.csv(extra$result$mean,file.path(out,'extra_split_performance.csv'),row.names=FALSE)
cond<-capture_run(function()run_cv(d,repeats=5,conditional=TRUE));stopifnot(cond$ok)
write.csv(cond$result$mean,file.path(out,'conditional_censoring_performance.csv'),row.names=FALSE)
saveRDS(list(primary=main$warnings,extended=ext$warnings,temporal=tem$warnings,extra=extra$warnings,conditional=cond$warnings),file.path(scratch,'warnings.rds'))
years<-do.call(rbind,lapply(sort(unique(bundle$d$year)),function(y){z<-bundle$d[bundle$d$year==y,];data.frame(year=y,n=nrow(z),unknown_stage=sum(z$stage=='Unknown'),alive=sum(z$event==0),max_followup=max(z$time),censored_under72=sum(z$event==0&z$time<72),eligible_primary=y<=2014,eligible_extension=y<=2017)}))
write.csv(years,file.path(out,'diagnosis_year_audit.csv'),row.names=FALSE)
risk<-do.call(rbind,lapply(list(primary=d,extended=extended),function(a)do.call(rbind,lapply(1:3,function(lm){z<-landmark_data(a,lm);data.frame(landmark=lm,n=nrow(z),deaths=sum(z$e),survive36=sum(z$t>=36&z$e==0),censored36=sum(z$t<36&z$e==0))}))))
risk$cohort<-rep(c('primary','extended'),each=3);write.csv(risk,file.path(out,'risk_sets.csv'),row.names=FALSE)
cat('ALL EMPIRICAL SENSITIVITIES COMPLETE\n');print(main$result$mean);print(contrasts_from(main$result$mean))
