source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/empirical_surface_core.R'))
emp<-readRDS(file.path(root,'work/registry/primary_data.rds'));surface<-readRDS(file.path(root,'work/focus/empirical_surface.rds'))
gen<-function(n,a=1){z<-emp[sample.int(nrow(emp),n,replace=TRUE),c('age','sex','year','hist','stage')];z$freq<-1L;z$id<-seq_len(n);hz<-surface_hazards(z,surface$raw,a,surface$phase_weights);res<-rexp(n);et<-rep(Inf,n)
 for(j in 1:72){ix<-is.infinite(et)&res<=hz[,j];et[ix]<-j-1+res[ix]/hz[ix,j];res<-res-hz[,j]};ct<-rexp(n,.0015);z$time<-pmin(et,ct,72);z$event<-as.integer(et<=ct&et<=72);z}
cv_pair<-function(d,keep_diag=FALSE){scores<-numeric(5);warnings<-errors<-fallback<-0L
 for(r in 1:5){set.seed(20261023+100*r);fold<-sample(rep(1:5,length.out=nrow(d)));num<-den<-0
 for(k in 1:5){tr<-d[fold!=k,];va<-d[fold==k&d$time>36,];basis<-make_basis(tr);tt<-tr[tr$time>36,];tt$t<-pmin(tt$time-36,36);tt$e<-as.integer(tt$event==1&tt$time-36<=36);va$t<-pmin(va$time-36,36);va$e<-as.integer(va$event==1&va$time-36<=36);wt<-cw(tt,va)*va$freq;km<-km_target(tr,36,36)
 fs<-list(safe_fit(function()fit_pe(tr,'TV',0,72,FALSE,basis)),safe_fit(function()fit_pe(tt,'TV',36,72,FALSE,basis)))
 pp<-lapply(fs,function(ff)prediction_or_km(ff,function(f)predict_pe(f,va,36,36),nrow(va),km));num<-num+sum(wt*(((1-va$e)-pp[[1]]$p)^2-((1-va$e)-pp[[2]]$p)^2));den<-den+sum(va$freq)
 warnings<-warnings+sum(vapply(fs,function(x)nzchar(x$warnings),TRUE));errors<-errors+sum(vapply(fs,function(x)nzchar(x$error),TRUE));fallback<-fallback+sum(vapply(pp,function(x)sum(x$bad),0L))
 };scores[r]<-num/den};list(estimate=mean(scores),warnings=warnings,errors=errors,fallback=fallback)}
truth_pair<-function(d,a=1,reg=FALSE){b<-make_basis(d);tr<-d[d$time>36,];tr$t<-pmin(tr$time-36,36);tr$e<-as.integer(tr$event==1&tr$time-36<=36);fold<-sample(rep(1:3,length.out=nrow(d)));fl<-sample(rep(1:3,length.out=nrow(tr)));km<-km_target(d,36,36)
 fs<-list(F0=safe_fit(function()fit_pe(d,'TV',0,72,reg,b,fold)),L0=safe_fit(function()fit_pe(tr,'TV',36,72,reg,b,fl)))
 hz<-surface_hazards(emp,surface$raw,a,surface$phase_weights);w<-exp(-rowSums(hz[,1:36]));w<-w/sum(w);p<-exp(-rowSums(hz[,37:72]));pr<-sapply(fs,function(ff)prediction_or_km(ff,function(f)predict_pe(f,emp,36,36),nrow(emp),km)$p)
 list(improvement=sum(w*((pr[,1]-p)^2-(pr[,2]-p)^2)),predictions=pr,truth=p,w=w,nrisk=nrow(tr),warnings=sum(vapply(fs,function(x)nzchar(x$warnings),TRUE)),errors=sum(vapply(fs,function(x)nzchar(x$error),TRUE)))}
