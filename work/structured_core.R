source(file.path(root,'work/reliability_core.R'));source(file.path(root,'work/fast_poisson.R'))
trajectory<-c('Matched constant24to72','Attenuation36','Reversal36','Reversal48','Smooth24to72','History24to36','Estimated annual')
cells<-expand.grid(trajectory=trajectory,information=c('N7337','N7337 fewer survivors','N25000'),stringsAsFactors=FALSE)
cells$ntrain<-ifelse(cells$information=='N25000',25000L,7337L);cells$early_multiplier<-ifelse(cells$information=='N7337 fewer survivors',1.5,1);cells$cell<-seq_len(nrow(cells));cells<-cells[!(cells$trajectory=='Estimated annual'&cells$information!='N7337'),]
cells$cell<-seq_len(nrow(cells))
hazard_structured<-function(z,g){
 if(g$trajectory=='Estimated annual')return(surface_hazards(z,surface$raw,1,surface$phase_weights))
 x<-features(z,surface$raw$basis);hs<-surface$raw$hs;late<-drop(hs[,3:6,drop=FALSE]%*%(surface$phase_weights[3:6]/sum(surface$phase_weights[3:6])))
 late[5]<-.6
 co<-hs[,rep(1:2,each=12),drop=FALSE];co<-cbind(co,matrix(late,nrow=6,ncol=48))
 j<-5L;mm<-1:72;base<-late[j]
 if(g$trajectory=='Attenuation36')co[j,mm>36]<-base-.4
 if(g$trajectory=='Reversal36')co[j,mm>36]<-base-.8
 if(g$trajectory=='Reversal48')co[j,mm>48]<-base-.8
 if(g$trajectory=='Smooth24to72')co[j,mm>24]<-base-.8*(mm[mm>24]-24)/48
 if(g$trajectory=='History24to36')co[j,mm>24&mm<=36]<-base+.8
 fixed <- 0.025*(z$age-74)+.18*(z$sex=='Male')-.015*(z$year-2009)
 eta<-outer(fixed,rep(1,72))+x[,6:11,drop=FALSE]%*%co
 hz<-exp(sweep(eta,2,surface$raw$baseline[rep(1:6,each=12)],'+'));hz[,1:36]<-hz[,1:36]*g$early_multiplier;hz
}
gen_structured<-function(g){z<-emp[sample.int(nrow(emp),g$ntrain,replace=TRUE),c('age','sex','year','hist','stage')];z$freq<-1L;z$id<-seq_len(nrow(z));hz<-hazard_structured(z,g);res<-rexp(nrow(z));et<-rep(Inf,nrow(z));for(j in 1:72){ix<-is.infinite(et)&res<=hz[,j];et[ix]<-j-1+res[ix]/hz[ix,j];res<-res-hz[,j]};ct<-rexp(nrow(z),.0015);z$time<-pmin(et,ct,72);z$event<-as.integer(et<=ct&et<=72);z}
fit_structured<-function(z,g){b<-make_basis(z);tr<-z[z$time>36,];tr$t<-pmin(tr$time-36,36);tr$e<-as.integer(tr$event==1&tr$time-36<=36);fl<-sample(rep(1:3,length.out=nrow(z)));ll<-sample(rep(1:3,length.out=nrow(tr)))
 fs<-list(F0_U=safe_fit(function()fit_pe(z,'TV',0,72,FALSE,b)),L0_U=safe_fit(function()fit_pe(tr,'TV',36,72,FALSE,b)),F0_R=safe_fit(function()fit_pe(z,'TV',0,72,TRUE,b,fl)),L0_R=safe_fit(function()fit_pe(tr,'TV',36,72,TRUE,b,ll)))
 km<-km_target(z,36,36);hz<-hazard_structured(emp,g);w<-exp(-rowSums(hz[,1:36]));w<-w/sum(w);p<-exp(-rowSums(hz[,37:72]));pp<-lapply(fs,function(f)prediction_or_km(f,function(q)predict_pe(q,emp,36,36),nrow(emp),km));pr<-sapply(pp,`[[`,'p');ms<-colSums((pr-p)^2*w)
 list(predictions=pr,improvement=c(U=ms['F0_U']-ms['L0_U'],R=ms['F0_R']-ms['L0_R']),MSE=ms,nrisk=nrow(tr),events=sum(tr$e),warnings=vapply(fs,function(x)nzchar(x$warnings),TRUE),errors=vapply(fs,function(x)nzchar(x$error),TRUE),fallback=vapply(pp,function(x)sum(x$bad),0L))}
