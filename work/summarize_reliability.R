root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);out<-file.path(root,'outputs/reliability')
if(file.exists(file.path(out,'coverage_intervals.csv'))){
ci<-read.csv(file.path(out,'coverage_intervals.csv'));ref<-read.csv(file.path(out,'coverage_reference.csv'));rows<-list()
for(a in c(0,1))for(m in c('Percentile','Basic','Normal')){q<-ci[ci$amplitude==a&ci$method==m,];t<-ref$reference[ref$amplitude==a];se<-ref$reference_MCSE[ref$amplitude==a];covered<-q$lower<=t&q$upper>=t;n<-nrow(q);p<-mean(covered);z<-1.96;center<-(p+z^2/(2*n))/(1+z^2/n);half<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n)
 rows[[length(rows)+1]]<-data.frame(amplitude=a,method=m,coverage=p,coverage_MCSE=sqrt(p*(1-p)/n),coverage_Wilson_lower=center-half,coverage_Wilson_upper=center+half,mean_width=mean(q$upper-q$lower),median_width=median(q$upper-q$lower),point_mean=mean(q$estimate),reference=t,reference_MCSE=se,coverage_entire_reference_band=mean(q$lower<=t-1.96*se&q$upper>=t+1.96*se),coverage_any_reference_band=mean(q$lower<=t+1.96*se&q$upper>=t-1.96*se),below_reference=mean(q$upper<t),above_reference=mean(q$lower>t),outer_datasets=n,bootstrap_per_dataset=300)}
write.csv(do.call(rbind,rows),file.path(out,'coverage_summary.csv'),row.names=FALSE)
}
bv<-read.csv(file.path(out,'precision_bias_variance.csv'));cc<-read.csv(file.path(out,'precision_simulation_contrasts.csv'));rr<-list()
bv$variance_unbiased<-bv$variance*bv$repetitions/(bv$repetitions-1);bv$squared_bias_corrected<-bv$squared_bias-bv$variance/(bv$repetitions-1);write.csv(bv,file.path(out,'precision_bias_variance.csv'),row.names=FALSE)
for(i in seq_len(nrow(cc))){g<-cc[i,];a<-bv[bv$cell==g$cell&bv$model=='F0_R',];b<-bv[bv$cell==g$cell&bv$model==g$destination,];bias_gain<-a$squared_bias-b$squared_bias;variance_cost<-b$variance-a$variance;stopifnot(abs(bias_gain-variance_cost-g$improvement)<1e-10)
 rr[[i]]<-cbind(g,bias_reduction=bias_gain,variance_increase=variance_cost,F0_squared_bias=a$squared_bias,refit_squared_bias=b$squared_bias,F0_variance=a$variance,refit_variance=b$variance,net_MSE_change=b$MSE-a$MSE)}
write.csv(do.call(rbind,rr),file.path(out,'precision_bias_variance_contrasts.csv'),row.names=FALSE)
old<-read.csv(file.path(root,'outputs/focus/empirical_bias_variance.csv'));x<-old[old$ntrain==7337&old$amplitude==1&old$model=='F0_R',];y<-old[old$ntrain==7337&old$amplitude==1&old$model=='L0_R',]
write.csv(data.frame(F0_squared_bias=x$squared_bias,L0_squared_bias=y$squared_bias,bias_reduction=x$squared_bias-y$squared_bias,F0_variance=x$variance,L0_variance=y$variance,variance_increase=y$variance-x$variance,net_MSE_change=y$MSE-x$MSE),file.path(out,'original_panel_bias_variance_contrast.csv'),row.names=FALSE)
cat('Available reliability summaries complete; coverage is summarized only when its full result file is present.\n')
