root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/reliability_core.R'));source(file.path(root,'work/fast_poisson.R'))
out<-file.path(root,'outputs/presentation');dir.create(out,recursive=TRUE,showWarnings=FALSE)
scratch<-file.path(root,'work/presentation/fallback');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
numerical_fit<-fit_path
structural_fit<-function(d,type,start,end,basis,penalized=FALSE){
 rr<-exposure_rows(d,start,end,FALSE);x<-design(features(d,basis),rr,type)
 tf<-transform_fit(x,d$freq[rr$i]);ee<-eigen(crossprod(x),symmetric=TRUE)
 null<-ee$vectors[,ee$values<max(ee$values)*1e-10,drop=FALSE]
 list(beta=matrix(0,ncol(tf$x),1),tf=tf,basis=basis,type=type,start=start,end=end,null=null,converged=TRUE,rank=qr(tf$x)$rank)
}
cv_diag<-function(d,actual=FALSE){
 fit_path<<-if(actual)numerical_fit else structural_fit
 z<-matrix(0,2,9,dimnames=list(c('F0','L0'),c('fits','errors','warnings','requests','fallback','weighted_requests','weighted_fallback','folds_with_fallback','nonconvergence')))
 num<-den<-numeric(5)
 for(r in 1:5){set.seed(20261023+100*r);fold<-sample(rep(1:5,length.out=nrow(d)))
  for(k in 1:5){tr<-d[fold!=k,];va<-d[fold==k&d$time>36,];basis<-make_basis(tr);tt<-tr[tr$time>36,]
   tt$t<-pmin(tt$time-36,36);tt$e<-as.integer(tt$event==1&tt$time-36<=36)
   va$t<-pmin(va$time-36,36);va$e<-as.integer(va$event==1&va$time-36<=36)
   km<-if(actual)km_target(tr,36,36)else .5
   fs<-list(safe_fit(function()fit_pe(tr,'TV',0,72,FALSE,basis)),safe_fit(function()fit_pe(tt,'TV',36,72,FALSE,basis)))
   pp<-lapply(fs,function(ff)prediction_or_km(ff,function(f)predict_pe(f,va,36,36),nrow(va),km))
   for(m in 1:2)z[m,]<-z[m,]+c(1,nzchar(fs[[m]]$error),nzchar(fs[[m]]$warnings),nrow(va),sum(pp[[m]]$bad),sum(va$freq),sum(va$freq[pp[[m]]$bad]),any(pp[[m]]$bad),!is.null(fs[[m]]$f)&&!fs[[m]]$f$converged)
   if(actual){wt<-cw(tt,va)*va$freq;num[r]<-num[r]+sum(wt*(((1-va$e)-pp[[1]]$p)^2-((1-va$e)-pp[[2]]$p)^2));den[r]<-den[r]+sum(va$freq)}
  }
 }
 data.frame(model=rownames(z),z,estimate=if(actual)mean(num/den)else NA_real_,row.names=NULL)
}
one<-function(i){path<-file.path(scratch,sprintf('%03d.rds',i));if(file.exists(path))return(i)
 old<-readRDS(file.path(root,'work/reliability/coverage',sprintf('%03d.rds',i)))
 set.seed(2026103200+i);d<-gen(2500,old$amplitude)
 actual<-old$errors>0
 run<-function(actual){rr<-list();for(b in 0:300){if(b==0)z<-d else {set.seed(2026200000+i*1000+b);w<-tabulate(sample.int(2500,2500,replace=TRUE),nbins=2500);z<-d[w>0,];z$freq<-w[w>0]}
  q<-cv_diag(z,actual);q$bootstrap<-b;rr[[b+1]]<-q
  if(actual)stopifnot(abs(q$estimate[1]-if(b==0)old$point else old$bootstrap[b])<1e-8)
 };do.call(rbind,rr)}
 rr<-run(actual)
 if(sum(rr$fallback)!=old$fallback||sum(rr$errors)!=old$errors){actual<-TRUE;rr<-run(TRUE)}
 stopifnot(sum(rr$fallback)==old$fallback,sum(rr$errors)==old$errors,sum(rr$warnings)==old$warnings)
 rr$index<-i;rr$amplitude<-old$amplitude;rr$numerical_replay<-actual
 saveRDS(rr,path);cat('Fallback audit',i,'complete; numerical=',actual,'\n');i
}
args<-commandArgs(TRUE)
if('benchmark'%in%args){print(system.time(one(1)));quit()}
cl<-parallel::makePSOCKcluster(10,outfile=file.path(scratch,'workers.log'))
parallel::clusterExport(cl,c('root','out','scratch'))
invisible(parallel::clusterEvalQ(cl,{source(file.path(root,'work/reliability_core.R'));source(file.path(root,'work/fast_poisson.R'));numerical_fit<-fit_path}))
parallel::clusterExport(cl,c('structural_fit','cv_diag','one'))
invisible(parallel::parLapplyLB(cl,1:200,one));parallel::stopCluster(cl)
rr<-do.call(rbind,lapply(1:200,function(i)readRDS(file.path(scratch,sprintf('%03d.rds',i)))))
write.csv(rr,file.path(out,'coverage_fallback_by_resample_model.csv'),row.names=FALSE)
ans<-list()
for(a in 0:1)for(scope in c('Original','Bootstrap','Combined'))for(m in c('F0','L0')){
 q<-rr[rr$amplitude==a&rr$model==m,];if(scope=='Original')q<-q[q$bootstrap==0,];if(scope=='Bootstrap')q<-q[q$bootstrap>0,]
 v<-as.list(colSums(q[,c('fits','errors','warnings','requests','fallback','weighted_requests','weighted_fallback','folds_with_fallback','nonconvergence')]))
 b<-aggregate(fallback~index,q,sum);v<-c(list(amplitude=a,scope=scope,model=m,resamples=nrow(q),outer_datasets=nrow(b)),v)
 v$prediction_fallback_fraction<-v$fallback/v$requests;v$weighted_fallback_fraction<-v$weighted_fallback/v$weighted_requests
 v$error_fraction<-v$errors/v$fits;v$resamples_with_fallback<-sum(q$fallback>0);v$resample_affected_fraction<-mean(q$fallback>0)
 v$outer_with_fallback<-sum(b$fallback>0);v$outer_affected_fraction<-mean(b$fallback>0)
 v$median_fallback_per_resample<-median(q$fallback);v$p95_fallback_per_resample<-unname(quantile(q$fallback,.95));v$max_fallback_per_resample<-max(q$fallback)
 ans[[length(ans)+1]]<-as.data.frame(v)
}
write.csv(do.call(rbind,ans),file.path(out,'coverage_fallback_denominators.csv'),row.names=FALSE)
writeLines(c('Reporting audit only: no new mechanism, model, sample, interval, or model ranking.','Original saved seeds, patient multiplicities, folds, age bases and design null-space criterion are reconstructed.','No-error outer datasets use design-based flag reconstruction; error-containing or discrepant datasets undergo actual numerical replay, with point and all300 bootstrap paired statistics checked<1e-8. Every outer fallback/error/warning total must exactly match its saved checkpoint.','Prediction requests count unique evaluation rows repeatedly across five CV repetitions and resamples. Frequency-weighted requests count bootstrap multiplicity. Neither is a count of distinct patients. Fits are model-fold numerical attempts. Affected-resample and outer-dataset denominators are reported separately.','The target is the complete pipeline including the same training-KM fallback, not hypothetical successful-fit-only performance.'),file.path(out,'fallback_audit_contract.txt'))
cat('FALLBACK REPORTING AUDIT COMPLETE\n')

r<-list();for(i in 1:2){old<-readRDS(file.path(root,'work/reliability/coverage',sprintf('%03d.rds',i)));set.seed(2026103200+i);d<-gen(2500,old$amplitude);for(b in c(0,73,300)){if(b==0)z<-d else{set.seed(2026200000+i*1000+b);w<-tabulate(sample.int(2500,2500,TRUE),nbins=2500);z<-d[w>0,];z$freq<-w[w>0]};a<-cv_diag(z,TRUE);v<-cv_diag(z,FALSE);stopifnot(identical(a[,2:10],v[,2:10]));delta<-abs(a$estimate[1]-if(b==0)old$point else old$bootstrap[b]);stopifnot(delta<1e-8);r[[length(r)+1]]<-data.frame(index=i,bootstrap=b,max_counter_difference=max(abs(as.matrix(a[,2:10])-as.matrix(v[,2:10]))),point_difference=delta)}}
write.csv(do.call(rbind,r),file.path(root,'outputs/presentation/structural_counter_validation.csv'),row.names=FALSE);cat('STRUCTURAL AND NUMERICAL COUNTERS MATCH\n')
