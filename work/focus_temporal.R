root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/mechanism_core.R'))
out<-file.path(root,'outputs/focus');scratch<-file.path(root,'work/focus');dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
d<-readRDS(file.path(root,'work/registry/primary_data.rds'))
bundle<-readRDS(file.path(root,'work/analysis_data.rds'));later<-bundle$d[bundle$d$year>=2018&bundle$d$year<=2021,];later$freq<-1L
stopifnot(!length(intersect(d$id,later$id)))
tasks<-data.frame(task=c('T1','T2'),landmark=c(1L,2L),horizon=36L,first_year=2018L,last_year=c(2019L,2018L))
write.csv(tasks,file.path(out,'temporal_design.csv'),row.names=FALSE)
audit<-list()
for(y in 2018:2021)for(s in 1:3){z<-later[later$year==y,];q<-z[z$time>s*12,];audit[[length(audit)+1]]<-data.frame(year=y,landmark=s,n_diagnosed=nrow(z),n_landmark=nrow(q),max_observation=max(z$time),n_observed_through_target=sum(q$time>=s*12+36),target_month=s*12+36,selected_task=ifelse(s==1&y<=2019,'T1',ifelse(s==2&y==2018,'T2','Not selected')))}
write.csv(do.call(rbind,audit),file.path(out,'temporal_followup_audit.csv'),row.names=FALSE)
writeLines(c('Temporal amendment specified before later performance is inspected; fixed diagnosis models fitted only to2004–2014(n7337).',
'Tasks:T1 year1landmark +36months for2018–2019 diagnoses;T2 year2landmark +36months for2018 diagnoses. Calendar eligibility only; no selection by realizedfollowup.',
'No year3+36month validation from2018onward: no observations through72months.2020–2021 are audited but cannot support the full chosen horizons.',
'F0,FPH,C3,L0 andtrainingKM locked from development cohort; no fitting/recalibration in later patients. Ridge sensitivities tuned in development only.',
'Later evaluation nuisance censoring survival is estimated within diagnosisyear in each landmark evaluation population; positivity and minimumG reported.',
'1000 patient bootstrap evaluation resamples, stratifiedbydiagnosisyear, refit censoring nuisance but keep prognostic models fixed. These intervals exclude training variation.',
'Retrospective temporal evaluation withinSEER; not an independent source or prospective deployment. Coding and covariate shifts reported.'),file.path(out,'temporal_contract.txt'))
set.seed(2026102001);basis<-make_basis(d);inner<-sample(rep(1:3,length.out=nrow(d)))
global<-list(FPH=safe_fit(function()fit_pe(d,'PH',0,72,FALSE,basis)),F0=safe_fit(function()fit_pe(d,'TV',0,72,FALSE,basis)),F0_R=safe_fit(function()fit_pe(d,'TV',0,72,TRUE,basis,inner)))
fits<-list();pred<-diag<-list();models<-c('KM','FPH','F0','L0','C3','F0_R','L0_R','C3_R')
censor_eval<-function(q){w<-rep(0,nrow(q));gh<-numeric()
 for(y in sort(unique(q$year))){ix<-which(q$year==y);z<-q[ix,];f<-survfit(Surv(t,as.integer(e==0&t<36))~1,data=z,weights=freq);g<-step_value(f$time,f$surv,pmin(z$t,36),left=TRUE,start=1)
  gh<-c(gh,step_value(f$time,f$surv,36,start=1));w[ix]<-ifelse(z$e==1|z$t>=36,1/pmax(g,.01),0)
 };list(w=w,min_G=min(gh))
}
for(j in seq_len(nrow(tasks))){g<-tasks[j,];s<-g$landmark*12;tr<-d[d$time>s,];tr$t<-pmin(tr$time-s,36);tr$e<-as.integer(tr$event==1&tr$time-s<=36)
 v<-later[later$year>=g$first_year&later$year<=g$last_year&later$time>s,];v$t<-pmin(v$time-s,36);v$e<-as.integer(v$event==1&v$time-s<=36)
 set.seed(2026102100+j);fold3<-sample(rep(1:3,length.out=nrow(tr)));km<-km_target(d,s,36)
 local<-list(L0=safe_fit(function()fit_pe(tr,'TV',s,s+36,FALSE,basis)),C3=safe_fit(function()unreg_cox(tr,basis)),L0_R=safe_fit(function()fit_pe(tr,'TV',s,s+36,TRUE,basis,fold3)),C3_R=safe_fit(function()ridge_cox(tr,basis,fold3)))
 q<-data.frame(id=v$id,landmark=g$landmark,year=v$year,t=v$t,e=v$e,freq=1,KM=km)
 for(m in c(names(global),names(local))){ff<-if(m%in%names(global))global[[m]]else local[[m]]
  pp<-prediction_or_km(ff,function(f)if(m=='C3')predict_uc(f,v)else if(m=='C3_R')predict_rc(f,v)else predict_pe(f,v,s,36),nrow(v),km);q[[m]]<-pp$p
  diag[[length(diag)+1]]<-data.frame(task=g$task,model=m,fit_error=ff$error,warnings=ff$warnings,fallback=sum(pp$bad),penalty=if(is.null(ff$f))NA_real_ else ff$f$strength)
 }
 cwz<-censor_eval(q);q$w<-cwz$w;q$task<-g$task;pred[[j]]<-q;fits[[g$task]]<-list(global=global,local=local)
 cat(g$task,'n=',nrow(q),'events=',sum(q$e),'horizon_survivors=',sum(q$t>=36&!q$e),'minG=',cwz$min_G,'\n')
}
p<-do.call(rbind,pred);saveRDS(p,file.path(scratch,'temporal_predictions.rds'));saveRDS(fits,file.path(scratch,'temporal_locked_fits.rds'));write.csv(do.call(rbind,diag),file.path(out,'temporal_fit_diagnostics.csv'),row.names=FALSE)
score<-function(q,cal=TRUE){rows<-list();wt<-q$freq*q$w;y<-q$e;known<-wt>0
 for(m in models){s<-q[[m]];ci<-sl<-ct<-NA_real_;if(cal&&m!='KM'){
  a<-data.frame(e=y[known],ch=log(-log(pmin(pmax(s[known],1e-8),1-1e-8))),w=wt[known])
  ff<-suppressWarnings(glm(e~ch,data=a,family=quasibinomial(link='cloglog'),weights=w));fi<-suppressWarnings(glm(e~1+offset(ch),data=a,family=quasibinomial(link='cloglog'),weights=w));ci<-coef(ff)[1];sl<-coef(ff)[2];ct<-coef(fi)[1]
 };rows[[m]]<-data.frame(model=m,Brier=sum(wt*((1-y)-s)^2)/sum(q$freq),AUC=if(m=='KM')NA_real_ else auc_weighted(y,1-s,wt),intercept=ci,slope=sl,CITL=ct,mean_prediction=sum(q$freq*s)/sum(q$freq))
 };do.call(rbind,rows)
}
sc<-rr<-br<-list();curves<-list()
set.seed(2026102201)
for(task in tasks$task){q<-p[p$task==task,];z<-score(q);z$task<-task;sc[[task]]<-z
 rr[[task]]<-data.frame(task=task,n=nrow(q),events=sum(q$e),earlier_censoring=sum(q$t<36&q$e==0),horizon_survivors=sum(q$t>=36&q$e==0),min_censoring_survival=censor_eval(q)$min_G)
 for(b in 1:1000){ix<-unlist(lapply(split(seq_len(nrow(q)),q$year),function(i)sample(i,length(i),replace=TRUE)));z<-q[ix,];z$w<-censor_eval(z)$w;ss<-tryCatch(score(z),error=function(e)NULL)
  if(!is.null(ss)){ss$task<-task;ss$replicate<-b;br[[length(br)+1]]<-ss}
 }
 for(m in c('KM','FPH','F0','L0')){if(m=='KM')next
  known<-q$w>0;a<-data.frame(e=q$e[known],ch=log(-log(pmin(pmax(q[[m]][known],1e-8),1-1e-8))),w=q$w[known])
  fit<-suppressWarnings(glm(e~ns(ch,df=3),family=quasibinomial(link='cloglog'),data=a,weights=w));xp<-seq(quantile(q[[m]],.05),quantile(q[[m]],.95),length.out=100);lp<-log(-log(xp));predicted<-1-predict(fit,newdata=data.frame(ch=lp),type='response')
  curves[[length(curves)+1]]<-data.frame(task=task,model=m,predicted=xp,observed=predicted)
 }
}
ss<-do.call(rbind,sc);bb<-do.call(rbind,br);write.csv(ss,file.path(out,'temporal_performance.csv'),row.names=FALSE);write.csv(do.call(rbind,rr),file.path(out,'temporal_risk_sets.csv'),row.names=FALSE);write.csv(bb,file.path(out,'temporal_evaluation_bootstrap.csv'),row.names=FALSE);write.csv(do.call(rbind,curves),file.path(out,'temporal_calibration_curves.csv'),row.names=FALSE)
cis<-contr<-list()
for(task in tasks$task)for(m in models)for(metric in c('Brier','AUC','intercept','slope','CITL')){v<-bb[bb$task==task&bb$model==m,metric];v<-v[is.finite(v)];if(!length(v))next
 cis[[length(cis)+1]]<-data.frame(task=task,model=m,metric=metric,estimate=ss[ss$task==task&ss$model==m,metric],lower=quantile(v,.025),upper=quantile(v,.975),resamples=length(v))}
for(task in tasks$task)for(ab in list(c('FPH','F0'),c('F0','L0'),c('F0','C3'),c('F0_R','L0_R'),c('F0_R','C3_R'))){a<-bb[bb$task==task&bb$model==ab[1],];b<-bb[bb$task==task&bb$model==ab[2],];b<-b[match(a$replicate,b$replicate),];diff<-a$Brier-b$Brier;pt<-ss[ss$task==task&ss$model==ab[1],'Brier']-ss[ss$task==task&ss$model==ab[2],'Brier']
 contr[[length(contr)+1]]<-data.frame(task=task,reference=ab[1],destination=ab[2],estimate=pt,lower=quantile(diff,.025),upper=quantile(diff,.975),resamples=length(diff))}
write.csv(do.call(rbind,cis),file.path(out,'temporal_performance_intervals.csv'),row.names=FALSE);write.csv(do.call(rbind,contr),file.path(out,'temporal_contrasts.csv'),row.names=FALSE)
summary_cov<-function(a,label){data.frame(cohort=label,n=nrow(a),median_age=median(a$age),male=mean(a$sex=='Male'),hist9052=mean(a$hist=='9052'),hist9051=mean(a$hist=='9051'),hist9050=mean(a$hist=='9050'),hist9053=mean(a$hist=='9053'),distant=mean(a$stage=='Distant'),unknown_stage=mean(a$stage=='Unknown'))}
write.csv(rbind(summary_cov(d,'Development 2004-2014'),summary_cov(later[later$year<=2019,],'Later 2018-2019')),file.path(out,'temporal_covariate_shift.csv'),row.names=FALSE)
cat('TEMPORAL VALIDATION COMPLETE\n');print(ss);print(do.call(rbind,contr))
