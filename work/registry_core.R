suppressPackageStartupMessages({library(survival);library(splines)})
models <- c('KM','C0','C1','C2','FPH','F0','C3')
predictors <- 'a1+a2+a3+sex+year+hist+stage'
coxformula <- as.formula(paste('Surv(t,e)~',predictors))
landmark_data <- function(a,lm) {
 z<-a[a$time>lm*12,,drop=FALSE]
 z$t<-pmin(z$time-lm*12,36)
 z$e<-as.integer(z$event==1 & z$time-lm*12<=36)
 z
}
step_value <- function(times,values,x,left=FALSE,start=0) {
 if(left)x<-x-1e-8
 i<-findInterval(x,times);c(start,values)[i+1]
}
cw <- function(train,val,conditional=FALSE) {
 if(conditional){
  fit<-coxph(Surv(t,1-e)~age+sex+hist+stage+year,data=train,weights=freq,ties='breslow',robust=FALSE,model=TRUE,x=TRUE)
  bh<-basehaz(fit,centered=FALSE)
  lp<-predict(fit,newdata=val,type='lp',reference='zero')
  g<-exp(-step_value(bh$time,bh$hazard,pmin(val$t,36),left=TRUE)*exp(lp))
 }else{
  fit<-survfit(Surv(t,1-e)~1,data=train,weights=freq)
  g<-step_value(fit$time,fit$surv,pmin(val$t,36),left=TRUE,start=1)
 }
 ifelse(val$e==1 | val$t>=36,1/pmax(g,.01),0)
}
bh_at<-function(fit,t){h<-basehaz(fit,centered=FALSE);step_value(h$time,h$hazard,t)}
diag_split<-function(a){
 a$t<-pmin(a$time,72);a$e<-as.integer(a$event==1&a$time<=72)
 a<-survSplit(Surv(t,e)~.,data=a,cut=seq(12,60,12),episode='bin',start='start')
 a$bin<-factor(a$bin,levels=1:6)
 a$phase<-factor(ifelse(as.integer(a$bin)==1,1,ifelse(as.integer(a$bin)==2,2,3)),levels=1:3)
 a$exposure<-a$t-a$start;a
}
prob_from_cloglog<-function(x)exp(-exp(pmin(pmax(x,-25),25)))
run_fold<-function(train,val,conditional=FALSE,detail=FALSE){
 stopifnot(length(intersect(train$id,val$id))==0)
 basis<-ns(rep(train$age,train$freq),df=3)
 train[,c('a1','a2','a3')]<-predict(basis,train$age)
 val[,c('a1','a2','a3')]<-predict(basis,val$age)
 dg<-train;dg$t<-pmin(dg$time,72);dg$e<-as.integer(dg$event==1&dg$time<=72)
 fit0<-coxph(coxformula,data=dg,weights=freq,ties='breslow',robust=FALSE,model=TRUE,x=TRUE)
 ds<-diag_split(train)
 fp<-glm(e~bin+a1+a2+a3+sex+year+hist+stage+offset(log(exposure)),family=poisson,data=ds,weights=freq)
 ff<-glm(e~bin+a1+a2+a3+sex+year+hist*phase+stage*phase+offset(log(exposure)),family=poisson,data=ds,weights=freq)
 if(!fp$converged || !ff$converged)stop('Poisson model did not converge')
 ans<-vector('list',3)
 for(lm in 1:3){
  tr<-landmark_data(train,lm);v<-landmark_data(val,lm)
  fit3<-coxph(coxformula,data=tr,weights=freq,ties='breslow',robust=FALSE,model=TRUE,x=TRUE)
  delta<-bh_at(fit0,lm*12+36)-bh_at(fit0,lm*12)
  tr$logh<-log(delta)+predict(fit0,newdata=tr,type='lp',reference='zero')
  v$logh<-log(delta)+predict(fit0,newdata=v,type='lp',reference='zero')
  tr$cw<-cw(tr,tr,conditional);known<-tr[tr$cw>0,,drop=FALSE]
  f1<-glm(e~1+offset(logh),data=known,weights=freq*cw,family=quasibinomial(link='cloglog'))
  f2<-glm(e~logh,data=known,weights=freq*cw,family=quasibinomial(link='cloglog'))
  if(!f1$converged || !f2$converged)stop('Recalibration did not converge')
  km<-survfit(Surv(t,e)~1,data=tr,weights=freq)
  pkm<-rep(step_value(km$time,km$surv,36,start=1),nrow(v))
  expo_pred<-function(f){
   hazards<-sapply((lm+1):(lm+3),function(j){q<-v;q$bin<-factor(j,levels=1:6);q$phase<-factor(ifelse(j==1,1,ifelse(j==2,2,3)),levels=1:3);q$exposure<-12;predict(f,newdata=q,type='response')})
   exp(-rowSums(hazards))
  }
  pred<-data.frame(id=v$id,landmark=lm,t=v$t,e=v$e,freq=v$freq,w=cw(tr,v,conditional),KM=pkm,C0=prob_from_cloglog(v$logh),C1=1-predict(f1,newdata=v,type='response'),C2=1-predict(f2,newdata=v,type='response'),FPH=expo_pred(fp),F0=expo_pred(ff),C3=exp(-bh_at(fit3,36)*exp(predict(fit3,newdata=v,type='lp',reference='zero'))))
  if(detail)pred<-cbind(pred,v[,c('age','sex','year','hist','stage')])
  stopifnot(all(is.finite(as.matrix(pred[,models]))),all(as.matrix(pred[,models])>=0),all(as.matrix(pred[,models])<=1))
  ans[[lm]]<-pred
 }
 do.call(rbind,ans)
}
auc_weighted<-function(y,risk,w){
 o<-order(risk);y<-y[o];risk<-risk[o];w<-w[o]
 g<-cumsum(c(TRUE,diff(risk)!=0));v<-rowsum(cbind(w*y,w*(1-y)),g,reorder=FALSE)
 if(sum(v[,1])*sum(v[,2])==0)return(NA_real_)
 sum(v[,1]*(c(0,head(cumsum(v[,2]),-1))+.5*v[,2]))/(sum(v[,1])*sum(v[,2]))
}
score_predictions<-function(p,calibrate=TRUE){
 rows<-list()
 for(lm in 1:3){
  q<-p[p$landmark==lm,,drop=FALSE];wt<-q$freq*q$w;known<-wt>0;y<-q$e
  for(m in models){
   s<-q[[m]];bs<-sum(wt*((1-y)-s)^2)/sum(q$freq)
   a<-if(m=='KM')NA_real_ else auc_weighted(y,1-s,wt)
   ci<-cs<-citl<-NA_real_
   if(calibrate&&m!='KM'){
    z<-data.frame(e=y[known],ch=log(pmax(-log(pmin(pmax(s[known],1e-8),1-1e-8)),1e-8)),w=wt[known])
    ca<-glm(e~ch,data=z,family=quasibinomial(link='cloglog'),weights=w)
    ca0<-glm(e~1+offset(ch),data=z,family=quasibinomial(link='cloglog'),weights=w)
    ci<-unname(coef(ca)[1]);cs<-unname(coef(ca)[2]);citl<-unname(coef(ca0)[1])
   }
   rows[[length(rows)+1]]<-data.frame(landmark=lm,model=m,n=sum(q$freq),Brier=bs,AUC=a,calibration_intercept=ci,calibration_slope=cs,CITL=citl,predicted_survival=sum(q$freq*s)/sum(q$freq),observed_survival=sum(wt*(1-y))/sum(wt))
  }
 }
 do.call(rbind,rows)
}
run_cv<-function(d,repeats=5,seed=20261023,keep=FALSE,conditional=FALSE,calibrate=TRUE){
 if(!'freq'%in%names(d))d$freq<-1L
 scores<-preds<-list()
 for(r in seq_len(repeats)){
  set.seed(seed+100*r)
  fold<-sample(rep(1:5,length.out=nrow(d)))
  pp<-lapply(1:5,function(k)run_fold(d[fold!=k,,drop=FALSE],d[fold==k,,drop=FALSE],conditional,keep))
  pp<-do.call(rbind,pp);pp$repeat_id<-r
  sc<-score_predictions(pp,calibrate);sc$repeat_id<-r;scores[[r]]<-sc
  if(keep)preds[[r]]<-pp
 }
 ss<-do.call(rbind,scores)
 mean_scores<-aggregate(ss[,c('Brier','AUC','calibration_intercept','calibration_slope','CITL','predicted_survival','observed_survival')],list(landmark=ss$landmark,model=ss$model),function(x)if(all(is.na(x)))NA_real_ else mean(x,na.rm=TRUE))
 mean_scores$n<-ss$n[match(paste(mean_scores$landmark,mean_scores$model),paste(ss$landmark,ss$model))]
 list(mean=mean_scores,by_repeat=ss,predictions=if(keep)do.call(rbind,preds) else NULL)
}
contrasts_from<-function(sc){
 pairs<-list(c('C0','C3'),c('FPH','F0'),c('F0','C3'),c('KM','F0'),c('C0','FPH'))
 out<-list()
 for(lm in 1:3)for(pair in pairs){
  a<-sc[sc$landmark==lm&sc$model==pair[1],];b<-sc[sc$landmark==lm&sc$model==pair[2],]
  out[[length(out)+1]]<-data.frame(landmark=lm,reference=pair[1],destination=pair[2],Brier_improvement=a$Brier-b$Brier,AUC_improvement=b$AUC-a$AUC)
 }
 do.call(rbind,out)
}
capture_run<-function(fun){
 warn<-character()
 res<-tryCatch(withCallingHandlers(fun(),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
 list(ok=!inherits(res,'error'),result=if(inherits(res,'error'))NULL else res,error=if(inherits(res,'error'))conditionMessage(res) else '',warnings=unique(warn))
}


