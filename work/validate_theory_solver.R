root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/structured_core.R'));fast<-fit_path;original<-reference_fit_path
out<-file.path(root,'outputs/theory')
v<-do.call(rbind,lapply(seq_len(nrow(cells)),function(ci){g<-cells[ci,];set.seed(2027110000+ci*100000+1);d<-gen_structured(g);b<-make_basis(d);tt<-d[d$time>36,];tt$t<-pmin(tt$time-36,36);tt$e<-as.integer(tt$event==1&tt$time-36<=36);km<-km_target(d,36,36)
 hz<-hazard_structured(emp,g);w<-exp(-rowSums(hz[,1:36]));w<-w/sum(w);truth<-exp(-rowSums(hz[,37:72]));paths<-lapply(list(fast,original),function(fn){assign('fit_path',fn,envir=.GlobalEnv);fs<-list(safe_fit(function()fit_pe(d,'TV',0,72,FALSE,b)),safe_fit(function()fit_pe(tt,'TV',36,72,FALSE,b)));sapply(fs,function(f)prediction_or_km(f,function(q)predict_pe(q,emp,36,36),nrow(emp),km)$p)});a<-paths[[1]];b<-paths[[2]];ma<-colSums((a-truth)^2*w);mb<-colSums((b-truth)^2*w);data.frame(cell=ci,max_prediction_difference=max(abs(a-b)),max_MSE_difference=max(abs(ma-mb)),gain_difference=diff(ma)-diff(mb))}))
assign('fit_path',fast,envir=.GlobalEnv);set.seed(2026110201);d<-gen(7337,1);a<-cv_pair(d);assign('fit_path',original,envir=.GlobalEnv);b<-cv_pair(d);cv<-data.frame(N=7337,fast=a$estimate,original=b$estimate,difference=a$estimate-b$estimate)
write.csv(v,file.path(out,'structured_solver_validation.csv'),row.names=FALSE);write.csv(cv,file.path(out,'registry_CV_solver_validation.csv'),row.names=FALSE)
stopifnot(max(v$max_MSE_difference)<1e-7,abs(cv$difference)<1e-7)
print(v);print(cv);cat('NEW MECHANISM SOLVER VALIDATION COMPLETE\n')
