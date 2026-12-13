root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);out<-file.path(root,'outputs/theory')
z<-read.csv(file.path(out,'structured_bias_variance_contrasts.csv'));u<-z[z$information=='N7337'&z$estimator=='Unpenalized',];r<-z[z$information=='N7337'&z$estimator=='Ridge',]
key<-c('trajectory','ntrain','mean_riskset','mean_events','R','improvement','MCSE','bias_reduction','variance_increase');u<-u[,key];r<-r[,key];tab<-merge(u,r,by=c('trajectory','ntrain'),suffixes=c('_U','_R'),sort=FALSE)
write.csv(tab,file.path(out,'Main_Table_6_full_precision.csv'),row.names=FALSE)
presentation<-tab
for(nm in names(presentation)){if(grepl('improvement|MCSE|bias_reduction|variance_increase',nm)){presentation[[nm]]<-sprintf('%.3f',1000*presentation[[nm]]);names(presentation)[names(presentation)==nm]<-paste0(nm,'_x1000')}}
write.csv(presentation,file.path(out,'Main_Table_6_presentation.csv'),row.names=FALSE)
p<-read.csv(file.path(root,'outputs/reliability/temporal_extended_performance.csv'));ci<-read.csv(file.path(root,'outputs/reliability/temporal_extended_intervals.csv'));c<-read.csv(file.path(root,'outputs/reliability/temporal_extended_contrasts.csv'))
p<-p[p$task=='T3'&p$variant%in%c('Full','No year')&p$model%in%c('F0','L0'),];q<-ci[ci$task=='T3'&ci$variant%in%c('Full','No year')&ci$model%in%c('F0','L0')&ci$metric=='Brier',c('variant','model','lower','upper')]
write.csv(merge(p,q,by=c('variant','model')),file.path(out,'T3_full_and_no_year_performance.csv'),row.names=FALSE)
write.csv(c[c$task=='T3'&c$variant%in%c('Full','No year')&c$reference=='F0'&c$destination=='L0',],file.path(out,'T3_full_and_no_year_paired_differences.csv'),row.names=FALSE)
cat('CURRENT TABLE DATA EXPORTED\n')
