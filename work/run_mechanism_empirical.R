root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/registry_core.R'));source(file.path(root,'work/mechanism_core.R'))
out<-file.path(root,'outputs/mechanism');dir.create(out,recursive=TRUE,showWarnings=FALSE)
scratch<-file.path(root,'work/mechanism');dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
d<-readRDS(file.path(root,'work/registry/primary_data.rds'))
old<-readRDS(file.path(root,'work/registry/primary_results.rds'))$result$predictions
models<-c('C0','C3','FPH_U','F0_U','LPH_U','L0_U','FPH_R','F0_R','LPH_R','L0_R','C3_R','FS_R')
run_newfold<-function(train,val,r,k){
 stopifnot(!length(intersect(train$id,val$id)));set.seed(2026110100+100*r+k)
 basis<-make_basis(train);fold3<-sample(rep(1:3,length.out=nrow(train)))
 global<-list();diag<-list();allp<-list()
 for(type in c('PH','TV','SM'))for(reg in c(FALSE,TRUE)){
  if(type=='SM'&&!reg)next
  key<-paste0(if(type=='PH')'FPH' else if(type=='TV')'F0' else 'FS',if(reg)'_R' else '_U')
  ff<-safe_fit(function()fit_pe(train,type,0,72,reg,basis,fold3));global[[key]]<-ff
  diag[[length(diag)+1]]<-data.frame(repetition=r,fold=k,landmark=0,model=key,ntrain=nrow(train),error=ff$error,warnings=ff$warnings,strength=if(is.null(ff$f))NA_real_ else ff$f$strength,nonestimable=0)
 }
 for(lm in 1:3){s<-12*lm;h<-36;tr<-train[train$time>s,,drop=FALSE];v<-val[val$time>s,,drop=FALSE]
  tr$t<-pmin(tr$time-s,h);tr$e<-as.integer(tr$event==1&tr$time-s<=h)
  km<-km_target(train,s,h);q<-data.frame(id=v$id,landmark=lm,t=pmin(v$time-s,h),e=as.integer(v$event==1&v$time-s<=h),freq=v$freq)
  q$w<-cw(tr,transform(v,t=pmin(time-s,h),e=as.integer(event==1&time-s<=h)))
  prev<-old[old$repeat_id==r&old$landmark==lm,];ix<-match(v$id,prev$id);stopifnot(!anyNA(ix));q$C0<-prev$C0[ix];q$C3<-prev$C3[ix]
  for(key in names(global)){
   ff<-global[[key]];pr<-prediction_or_km(ff,function(f)predict_pe(f,v,s,h),nrow(v),km);q[[key]]<-pr$p
   diag[[length(diag)+1]]<-data.frame(repetition=r,fold=k,landmark=lm,model=key,ntrain=nrow(train),error='',warnings='',strength=if(is.null(ff$f))NA_real_ else ff$f$strength,nonestimable=sum(pr$bad))
  }
  f3<-sample(rep(1:3,length.out=nrow(tr)))
  for(type in c('PH','TV'))for(reg in c(FALSE,TRUE)){
   key<-paste0(if(type=='PH')'LPH' else 'L0',if(reg)'_R' else '_U')
   ff<-safe_fit(function()fit_pe(tr,type,s,s+h,reg,basis,f3));pr<-prediction_or_km(ff,function(f)predict_pe(f,v,s,h),nrow(v),km);q[[key]]<-pr$p
   diag[[length(diag)+1]]<-data.frame(repetition=r,fold=k,landmark=lm,model=key,ntrain=nrow(tr),error=ff$error,warnings=ff$warnings,strength=if(is.null(ff$f))NA_real_ else ff$f$strength,nonestimable=sum(pr$bad))
  }
  ff<-safe_fit(function()ridge_cox(tr,basis,f3));pr<-prediction_or_km(ff,function(f)predict_rc(f,v),nrow(v),km);q$C3_R<-pr$p
  diag[[length(diag)+1]]<-data.frame(repetition=r,fold=k,landmark=lm,model='C3_R',ntrain=nrow(tr),error=ff$error,warnings=ff$warnings,strength=if(is.null(ff$f))NA_real_ else ff$f$strength,nonestimable=sum(pr$bad))
  q<-cbind(q,v[,c('age','sex','hist','stage')]);q$repeat_id<-r;allp[[lm]]<-q
 }
 list(predictions=do.call(rbind,allp),diagnostics=do.call(rbind,diag))
}
args<-commandArgs(trailingOnly=TRUE)
if('benchmark'%in%args){set.seed(20261123);fold<-sample(rep(1:5,length.out=nrow(d)));print(system.time(z<-run_newfold(d[fold!=1,],d[fold==1,],1,1)));print(z$diagnostics);saveRDS(z,file.path(scratch,'benchmark.rds'));quit()}
res<-list()
for(r in 1:5){set.seed(20261023+100*r);fold<-sample(rep(1:5,length.out=nrow(d)))
 for(k in 1:5){path<-file.path(scratch,sprintf('empirical_%d_%d.rds',r,k));if(file.exists(path))z<-readRDS(path) else{z<-run_newfold(d[fold!=k,],d[fold==k,],r,k);saveRDS(z,path)};res[[length(res)+1]]<-z;cat('Empirical',r,k,'complete\n')}
}
p<-do.call(rbind,lapply(res,`[[`,'predictions'));dg<-do.call(rbind,lapply(res,`[[`,'diagnostics'))
saveRDS(p,file.path(scratch,'matched_predictions.rds'));write.csv(dg,file.path(out,'matched_fit_diagnostics.csv'),row.names=FALSE)
ss<-do.call(rbind,lapply(1:5,function(r){z<-score_predictions(p[p$repeat_id==r,]);z$repeat_id<-r;z}))
write.csv(ss,file.path(out,'matched_by_repeat.csv'),row.names=FALSE)
mm<-aggregate(ss[,c('Brier','AUC','calibration_intercept','calibration_slope','CITL')],ss[,c('landmark','model')],mean)
write.csv(mm,file.path(out,'matched_performance.csv'),row.names=FALSE)
cc<-list();pairs<-list(c('FPH_U','LPH_U'),c('F0_U','L0_U'),c('FPH_R','LPH_R'),c('F0_R','L0_R'),c('F0_R','C3_R'),c('F0_U','F0_R'),c('C3','C3_R'),c('F0_R','FS_R'))
for(lm in 1:3)for(ab in pairs){a<-ss[ss$landmark==lm&ss$model==ab[1],];b<-ss[ss$landmark==lm&ss$model==ab[2],];cc[[length(cc)+1]]<-data.frame(landmark=lm,reference=ab[1],destination=ab[2],improvement=mean(a$Brier-b$Brier),minimum_split_difference=min(a$Brier-b$Brier),maximum_split_difference=max(a$Brier-b$Brier))}
write.csv(do.call(rbind,cc),file.path(out,'matched_contrasts.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat('MATCHED EMPIRICAL COMPLETE\n');print(mm);print(do.call(rbind,cc))
