args=commandArgs(TRUE);root=normalizePath(args[1]);source(file.path(root,'work/structured_core.R'))
bundle=readRDS(args[2])$d
for(e in parse(file.path(root,'work/focus_temporal.R')))if(is.call(e)&&identical(e[[2]],as.name('censor_eval')))eval(e)
predict_old=predict_pe
predict_pe=function(...){z=predict_old(...);stopifnot(!any(z$bad));z$p}
old=design
cols=list(A=1:3,HS=6:11,AHS=c(1:3,6:11),All=1:11)
design=function(z,rows,type){
 a=old(z,rows,'TV')
 if(type=='TV')return(a)
 cbind(a,z[rows$i,cols[[type]],drop=FALSE]*(rows$t>=36))
}
compare=function(d,v,w,s=36,cap=FALSE){
 b=make_basis(d)
 pred=function(m){
 local=m=='L0'
 f=fit_pe(if(local)d[d$time>s,] else d,if(local)'TV' else m,if(local)s else 0,if(local)s+36 else 72,FALSE,b)
 p=predict_pe(f,v,s,36)
 if(cap)p=cbind(p,predict_pe(f,transform(v,year=2014),s,36))
 stopifnot(all(is.finite(p)));p
 }
 if(cap){
 p=cbind(pred('TV'),pred('L0'));colnames(p)=c('F0','Fcap','L0','Lcap')
 }else p=sapply(c('TV',names(cols),'L0'),pred)
 c(n=nrow(v),colSums((p-(1-v$e))^2*w)/nrow(v),if(!cap)c(maxdiff=max(abs(p[,'All']-p[,'L0']))))
}
res=list()
for(r in 1:5){
 set.seed(20261023+100*r);fold=sample(rep(1:5,length.out=nrow(emp)))
 for(k in 1:5){
 d=emp[fold!=k,];v=landmark_data(emp[fold==k,],3)
 res[[length(res)+1]]=c(r=r,k=k,compare(d,v,cw(landmark_data(d,3),v)*v$freq))
 }}
write.csv(do.call(rbind,res),'release.csv',row.names=FALSE)
tt=lapply(1:3,function(j){
 v=landmark_data(transform(subset(bundle,year>=c(2018,2018,2015)[j]&year<=c(2019,2018,2017)[j]),freq=1),j)
 compare(emp,v,censor_eval(v)$w,12*j,TRUE)
})
write.csv(do.call(rbind,tt),'cap.csv',row.names=FALSE)
