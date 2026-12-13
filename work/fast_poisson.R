reference_fit_path<-fit_path
fit_path<-function(d,type,start,end,basis,penalized=TRUE){
 if(penalized)return(reference_fit_path(d,type,start,end,basis,penalized))
 rr<-exposure_rows(d,start,end,FALSE);x<-design(features(d,basis),rr,type);w<-d$freq[rr$i];tf<-transform_fit(x,w);xx<-tf$x;off<-log(rr$exposure);y<-rr$y
 b<-rep(0,ncol(xx));base<-which(which(tf$keep)<=6);for(j in base){ix<-xx[,j]>0;b[j]<-log((sum(w[ix]*y[ix])+.1)/sum(w[ix]*rr$exposure[ix]))}
 eta<-drop(xx%*%b)+off;old<-sum(w*(exp(eta)-y*eta));conv<-FALSE
 for(it in 1:100){mu<-exp(eta);h<-crossprod(xx,xx*(w*mu));gr<-drop(crossprod(xx,w*(y-mu)));step<-tryCatch(drop(solve(h,gr)),error=function(e)drop(qr.solve(h,gr,tol=1e-10)))
  alpha<-1;for(ls in 1:30){nb<-b+alpha*step;ne<-drop(xx%*%nb)+off;nv<-sum(w*(exp(ne)-y*ne));if(is.finite(nv)&&nv<=old+1e-9)break;alpha<-alpha/2}
  b<-nb;eta<-ne;if(abs(nv-old)/(abs(nv)+.1)<1e-11){conv<-TRUE;break};old<-nv
 }
 ee<-eigen(crossprod(x),symmetric=TRUE);null<-ee$vectors[,ee$values<max(ee$values)*1e-10,drop=FALSE]
 list(beta=matrix(b,ncol=1),tf=tf,basis=basis,type=type,start=start,end=end,null=null,converged=conv,rank=qr(xx)$rank)
}
