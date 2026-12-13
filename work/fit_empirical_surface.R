root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/empirical_surface_core.R'))
out<-file.path(root,'outputs/focus');scratch<-file.path(root,'work/focus');dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
d<-readRDS(file.path(root,'work/registry/primary_data.rds'));basis<-make_basis(d);set.seed(2026102301);fold<-sample(rep(1:3,length.out=nrow(d)))
ff<-safe_fit(function()fit_pe(d,'AN',0,72,TRUE,basis,fold));stopifnot(!is.null(ff$f));f<-ff$f;raw<-surface_raw(f)
rr<-exposure_rows(d);pw<-vapply(1:6,function(j)sum(rr$exposure[rr$bin==j]*d$freq[rr$i[rr$bin==j]]),0.0);pw<-pw/sum(pw)
saveRDS(list(fit=f,raw=raw,phase_weights=pw),file.path(scratch,'empirical_surface.rds'))
rows<-list();names<-c('Histology 9050','Histology 9051','Histology 9053','Regional stage','Distant stage','Unknown stage')
for(j in 1:6)for(k in 1:6)rows[[length(rows)+1]]<-data.frame(term=names[k],year=j,log_hazard_ratio=raw$hs[k,j],hazard_ratio=exp(raw$hs[k,j]),exposure_weight=pw[j],selected_penalty=f$strength)
write.csv(do.call(rbind,rows),file.path(out,'empirical_effect_trajectories.csv'),row.names=FALSE)
haz<-surface_hazards(d,raw,1,pw);pred72<-exp(-rowSums(haz));lm_surv<-vapply(c(12,24,36),function(s)sum(exp(-rowSums(haz[,1:s,drop=FALSE]))),0.0)
write.csv(data.frame(landmark=1:3,observed_riskset=vapply(c(12,24,36),function(s)sum(d$time>s),1L),model_expected_event_survivors=lm_surv,model_expected_observed_riskset=lm_surv*exp(-.0015*c(12,24,36))),file.path(out,'empirical_surface_riskset_check.csv'),row.names=FALSE)
writeLines(c('Empirical plug-in surface: ridge piecewise exponential annual histology/stage effects, fitted only to2004–2014development cohort.',
'47designcoefficients:6annualbaseline+5constantage-spline/sex/year+36histology/stageannualcontrasts; baseline unpenalized; ridge grid0.1/1/10/100 chosen within3fold traininglikelihood.',
'Trajectory is an estimated predictive hazard surface, not a true or causal biological effect. Sparse late9051/9053effects and penalty choice add uncertainty.',
'Synthetic mechanisms use surface pointestimates as hypotheticaltruth; no claim that SEER proves reversal.',
'For amplitude a in0,.25,.5,.75,1,annual contrasts equal exposureweightedmean+a*(estimatedannualcontrast-mean). Baseline and othercoefficients held fixed.',
'Principal landmark36months; horizon36months;3trainingN2500/7337/25000;100independenttrainingsamples peramplitude-size cell,1500total. Fixedpanel768peramplitude sharedacrossN.',
'Knownsurvivorweighting and finite-ensemble bias/variance match prior protocol; regularization/fallback rules unchanged. Originalstress scenarios retained separately.',
'Design specified before inspecting new simulationrankings. Magnitude/timeprofile anchored to predictive estimates; conclusions conditional on this uncertain surface.'),file.path(out,'empirical_surface_contract.txt'))
write.csv(data.frame(selected_penalty=f$strength,warnings=ff$warnings,fit_error=ff$error,n=nrow(d)),file.path(out,'empirical_surface_fit_diagnostics.csv'),row.names=FALSE)
cat('EMPIRICAL SURFACE COMPLETE\n');print(do.call(rbind,rows));print(lm_surv)
