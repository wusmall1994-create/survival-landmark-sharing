root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);out<-file.path(root,'outputs/focus');dir.create(out,recursive=TRUE,showWarnings=FALSE)
base<-read.csv(file.path(root,'outputs/analysis/bootstrap_performance.csv'));point<-read.csv(file.path(root,'outputs/analysis/primary_performance.csv'))
lmboot<-read.csv(file.path(root,'outputs/mechanism/matched_bootstrap_performance.csv'));lmpoint<-read.csv(file.path(root,'outputs/mechanism/matched_performance.csv'))
rows<-list()
for(lm in 1:3)for(ab in list(c('FPH','F0'),c('F0','L0'),c('F0','C3'))){a<-base[base$landmark==lm&base$model==ab[1],];if(ab[2]=='L0'){b<-lmboot[lmboot$landmark==lm&lmboot$model=='L0_U',];ptb<-lmpoint[lmpoint$landmark==lm&lmpoint$model=='L0_U','Brier']}else{b<-base[base$landmark==lm&base$model==ab[2],];ptb<-point[point$landmark==lm&point$model==ab[2],'Brier']}
 b<-b[match(a$replicate,b$replicate),];v<-a$Brier-b$Brier;pt<-point[point$landmark==lm&point$model==ab[1],'Brier']-ptb;q<-quantile(v,c(.025,.975));se<-sd(v)
 ci<-list(Percentile=unname(q),Basic=unname(2*pt-rev(q)),Normal=pt+c(-1,1)*qnorm(.975)*se)
 for(method in names(ci)){z<-ci[[method]];rows[[length(rows)+1]]<-data.frame(landmark=lm,reference=ab[1],destination=ab[2],method=method,estimate=pt,lower=z[1],upper=z[2],bootstrap_mean=mean(v),bootstrap_SD=se,mean_shift=mean(v)-pt,shift_in_SD=(mean(v)-pt)/se,estimate_percentile=mean(v<=pt),includes_zero=z[1]<=0&z[2]>=0,repetitions=length(v))}
}
res<-do.call(rbind,rows);write.csv(res,file.path(out,'paired_interval_method_comparison.csv'),row.names=FALSE)
writeLines(c('Same300full-refit bootstrap replicates andsamefive-repetition pairedBrier estimator.',
'Percentile: empirical2.5/97.5quantiles. Basic:2*point minus reversedpercentiles. Normal:point+/-1.96bootstrapSD.',
'Intervalsensitivity does not establish coverage. No resampling of fixedpredictions is passedoff as full-training uncertainty.',
'Calibration percentile ranges remain descriptive because their displacement and coverage remain unresolved.'),file.path(out,'interval_sensitivity_contract.txt'))
print(res)
