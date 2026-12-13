root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/mechanism_core.R'))
scratch<-file.path(root,'work/mechanism/bootstrap');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
out<-file.path(root,'outputs/mechanism');d<-readRDS(file.path(root,'work/registry/primary_data.rds'))
original<-read.csv(file.path(root,'outputs/analysis/bootstrap_performance.csv'))
boot_one<-function(b){
 path<-file.path(scratch,sprintf('%03d.rds',b));if(file.exists(path))return(readRDS(path))
 set.seed(2026102500+b);fr<-tabulate(sample.int(nrow(d),nrow(d),replace=TRUE),nbins=nrow(d));a<-d[fr>0,];a$freq<-fr[fr>0]
 ss<-dg<-list()
 for(r in 1:5){set.seed(20261023+100*r);fold<-sample(rep(1:5,length.out=nrow(a)));sums<-den<-numeric(3*2);dim(sums)<-dim(den)<-c(3,2)
  for(k in 1:5){tr<-a[fold!=k,];va<-a[fold==k,];basis<-make_basis(tr)
   for(lm in 1:3){s<-lm*12;tt<-tr[tr$time>s,];v<-va[va$time>s,];tt$t<-pmin(tt$time-s,36);tt$e<-as.integer(tt$event==1&tt$time-s<=36);v$t<-pmin(v$time-s,36);v$e<-as.integer(v$event==1&v$time-s<=36)
    wt<-cw(tt,v)*v$freq;km<-km_target(tt,s,36)
    for(j in 1:2){type<-c('PH','TV')[j];ff<-safe_fit(function()fit_pe(tt,type,s,s+36,FALSE,basis));pr<-prediction_or_km(ff,function(f)predict_pe(f,v,s,36),nrow(v),km)
     sums[lm,j]<-sums[lm,j]+sum(wt*((1-v$e)-pr$p)^2);den[lm,j]<-den[lm,j]+sum(v$freq)
     if(nzchar(ff$error)||nzchar(ff$warnings)||any(pr$bad))dg[[length(dg)+1]]<-data.frame(replicate=b,repetition=r,fold=k,landmark=lm,model=c('LPH_U','L0_U')[j],error=ff$error,warnings=ff$warnings,fallback=sum(pr$bad))
    }
   }
  }
  ss[[r]]<-sums/den
 }
 mean<-Reduce('+',ss)/5
 ans<-data.frame(replicate=b,landmark=rep(1:3,2),model=rep(c('LPH_U','L0_U'),each=3),Brier=c(mean));res<-list(performance=ans,diagnostics=if(length(dg))do.call(rbind,dg)else NULL)
 saveRDS(res,path);if(b%%25==0)cat('Bootstrap',b,'\n');res
}
cl<-parallel::makePSOCKcluster(2,outfile=file.path(root,'work/mechanism/bootstrap_workers.log'))
parallel::clusterExport(cl,c('root','scratch','d'));invisible(parallel::clusterEvalQ(cl,{source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/mechanism_core.R'))}));parallel::clusterExport(cl,'boot_one')
invisible(parallel::parLapplyLB(cl,1:300,function(b){boot_one(b);b}));parallel::stopCluster(cl)
res<-lapply(1:300,function(b)readRDS(file.path(scratch,sprintf('%03d.rds',b))));pp<-do.call(rbind,lapply(res,`[[`,'performance'));dg<-do.call(rbind,lapply(res,`[[`,'diagnostics'))
write.csv(pp,file.path(out,'matched_bootstrap_performance.csv'),row.names=FALSE)
if(is.null(dg))dg<-data.frame(replicate=integer(),repetition=integer(),fold=integer(),landmark=integer(),model=character(),error=character(),warnings=character(),fallback=integer())
write.csv(dg,file.path(out,'matched_bootstrap_diagnostics.csv'),row.names=FALSE)
point<-read.csv(file.path(out,'matched_contrasts.csv'));rows<-list()
for(lm in 1:3)for(ab in list(c('FPH','LPH_U'),c('F0','L0_U'))){a<-original[original$landmark==lm&original$model==ab[1],];b<-pp[pp$landmark==lm&pp$model==ab[2],];b<-b[match(a$replicate,b$replicate),];diff<-a$Brier-b$Brier
 p<-point$improvement[point$landmark==lm&point$reference==paste0(ab[1],'_U')&point$destination==ab[2]]
 rows[[length(rows)+1]]<-data.frame(landmark=lm,reference=paste0(ab[1],'_U'),destination=ab[2],estimate=p,lower=quantile(diff,.025),upper=quantile(diff,.975),bootstrap_mean=mean(diff),repetitions=length(diff))
}
write.csv(do.call(rbind,rows),file.path(out,'matched_bootstrap_intervals.csv'),row.names=FALSE);cat('MATCHED BOOTSTRAP COMPLETE\n');print(do.call(rbind,rows))
