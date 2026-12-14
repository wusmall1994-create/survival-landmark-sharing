root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE);source(file.path(root,'work/structured_core.R'))
out<-file.path(root,'outputs/theory');scratch<-file.path(root,'work/theory/structured');dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
writeLines(c(
  'Six controlled trajectories at three information levels plus one empirical annual model.',
  'The distant-stage coefficient after month 24 is 0.6 in the control. Alternatives include attenuation, reversal, gradual change and a transient increase.',
  'Training sizes are 7,337 and 25,000. Multiplying early hazards by 1.5 also changes the composition of survivors.',
  'Compare unpenalized and ridge F0 and L0 fits on paired samples. Select ridge penalties by three-fold cross-validation.',
  'Use paired standard deviations from 100 pilot samples to target MCSE <= 0.00010 with at least 400 repetitions.'
), file.path(out, 'structured_simulation_contract.txt'))
one<-function(ci,r){path<-file.path(scratch,sprintf('%02d_%05d.rds',ci,r));if(file.exists(path))return(path);set.seed(2027110000+ci*100000+r);g<-cells[ci,];z<-gen_structured(g);v<-fit_structured(z,g);saveRDS(v,path,compress=FALSE);path}
cl<-parallel::makePSOCKcluster(3,outfile=file.path(scratch,'workers.log'));parallel::clusterExport(cl,c('root','scratch'));invisible(parallel::clusterEvalQ(cl,source(file.path(root,'work/structured_core.R'))));parallel::clusterExport(cl,'one')
grid<-expand.grid(ci=seq_len(nrow(cells)),r=1:100);parallel::clusterExport(cl,'grid');invisible(parallel::parLapplyLB(cl,seq_len(nrow(grid)),function(i)one(grid$ci[i],grid$r[i])))
cells$R<-vapply(seq_len(nrow(cells)),function(ci){z<-sapply(1:100,function(r)readRDS(file.path(scratch,sprintf('%02d_%05d.rds',ci,r)))$improvement);max(400,50*ceiling(1.15*(max(apply(z,1,sd))/.0001)^2/50))},0.0)
write.csv(cells,file.path(out,'structured_design.csv'),row.names=FALSE)
grid<-do.call(rbind,lapply(seq_len(nrow(cells)),function(ci)data.frame(ci=ci,r=seq_len(cells$R[ci]))));parallel::clusterExport(cl,'grid');invisible(parallel::parLapplyLB(cl,seq_len(nrow(grid)),function(i)one(grid$ci[i],grid$r[i])));parallel::stopCluster(cl)
cc<-bv<-dg<-list()
for(ci in seq_len(nrow(cells))){g<-cells[ci,];rr<-lapply(seq_len(g$R),function(r)readRDS(file.path(scratch,sprintf('%02d_%05d.rds',ci,r))));hz<-hazard_structured(emp,g);w<-exp(-rowSums(hz[,1:36]));w<-w/sum(w);truth<-exp(-rowSums(hz[,37:72]));n<-g$R
 for(m in c('F0_U','L0_U','F0_R','L0_R')){sm<-Reduce(`+`,lapply(rr,function(v)v$predictions[,m]));ss<-Reduce(`+`,lapply(rr,function(v)v$predictions[,m]^2));mn<-sm/n;sb<-sum((mn-truth)^2*w);va<-sum(pmax(0,ss/n-mn^2)*w);bv[[length(bv)+1]]<-cbind(g,data.frame(model=m,squared_bias=sb,training_variance=va,MSE=sb+va))
 dg[[length(dg)+1]]<-cbind(g,data.frame(model=m,warned=sum(vapply(rr,function(v)v$warnings[m],TRUE)),errors=sum(vapply(rr,function(v)v$errors[m],TRUE)),fallback=sum(vapply(rr,function(v)v$fallback[m],0L)),prediction_requests=n*nrow(emp)))}
 imp<-sapply(rr,`[[`,'improvement');for(j in 1:2)cc[[length(cc)+1]]<-cbind(g,data.frame(estimator=c('Unpenalized','Ridge')[j],improvement=mean(imp[j,]),MCSE=sd(imp[j,])/sqrt(n),mean_riskset=mean(vapply(rr,`[[`,0L,'nrisk')),mean_events=mean(vapply(rr,`[[`,0L,'events')),ridge_minus_unpenalized_gain=mean(imp[2,]-imp[1,]),paired_MCSE=sd(imp[2,]-imp[1,])/sqrt(n)))
}
write.csv(do.call(rbind,cc),file.path(out,'structured_contrasts.csv'),row.names=FALSE);write.csv(do.call(rbind,bv),file.path(out,'structured_components.csv'),row.names=FALSE);write.csv(do.call(rbind,dg),file.path(out,'structured_diagnostics.csv'),row.names=FALSE);cat('STRUCTURED SIMULATION COMPLETE\n')
