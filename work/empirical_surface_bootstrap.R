root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/empirical_surface_core.R'))
out<-file.path(root,'outputs/focus');scratch<-file.path(root,'work/focus/surface_bootstrap');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
d<-readRDS(file.path(root,'work/registry/primary_data.rds'))
one<-function(b){path<-file.path(scratch,sprintf('%03d.rds',b));if(file.exists(path))return(b)
 set.seed(2026102700+b);w<-tabulate(sample.int(nrow(d),nrow(d),replace=TRUE),nbins=nrow(d));z<-d[w>0,];z$freq<-w[w>0];fold<-sample(rep(1:3,length.out=nrow(z)))
 ff<-safe_fit(function()fit_pe(z,'AN',0,72,TRUE,make_basis(z),fold));res<-list(replicate=b,ok=!is.null(ff$f),error=ff$error,warnings=ff$warnings,co=if(is.null(ff$f))NULL else surface_raw(ff$f)$hs,strength=if(is.null(ff$f))NA_real_ else ff$f$strength)
 saveRDS(res,path);b}
cl<-parallel::makePSOCKcluster(2,outfile=file.path(root,'work/focus/surface_bootstrap_workers.log'));parallel::clusterExport(cl,c('root','scratch','d'));invisible(parallel::clusterEvalQ(cl,source(file.path(root,'work/empirical_surface_core.R'))));parallel::clusterExport(cl,'one');invisible(parallel::parLapplyLB(cl,1:200,one));parallel::stopCluster(cl)
rr<-lapply(1:200,function(b)readRDS(file.path(scratch,sprintf('%03d.rds',b))));dg<-do.call(rbind,lapply(rr,function(z)data.frame(replicate=z$replicate,ok=z$ok,error=z$error,warnings=z$warnings,strength=z$strength)));write.csv(dg,file.path(out,'empirical_surface_bootstrap_diagnostics.csv'),row.names=FALSE)
aa<-simplify2array(lapply(rr[vapply(rr,`[[`,TRUE,'ok')],`[[`,'co'));point<-read.csv(file.path(out,'empirical_effect_trajectories.csv'));names<-c('Histology 9050','Histology 9051','Histology 9053','Regional stage','Distant stage','Unknown stage');rows<-list()
for(j in 1:6)for(k in 1:6){v<-aa[k,j,];pt<-point$log_hazard_ratio[point$term==names[k]&point$year==j];qs<-quantile(v,c(.025,.975));rows[[length(rows)+1]]<-data.frame(term=names[k],year=j,estimate=pt,lower=qs[1],upper=qs[2],bootstrap_mean=mean(v),successful=length(v))}
write.csv(do.call(rbind,rows),file.path(out,'empirical_trajectory_resampling_ranges.csv'),row.names=FALSE)
cat('SURFACE BOOTSTRAP',sum(dg$ok),'of200;warnings',sum(nzchar(dg$warnings)),'\n')
