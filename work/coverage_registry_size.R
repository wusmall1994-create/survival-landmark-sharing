root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source(file.path(root,'work/reliability_core.R'));source(file.path(root,'work/fast_poisson.R'))
out<-file.path(root,'outputs/theory');scratch<-file.path(root,'work/theory/coverage');dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
contract <- c(
  'Annual hazard model with 7,337 patients. Compare F0 and L0 at month 36 over the next 36 months.',
  'For each of 100 datasets, repeat five-fold cross-validation five times in the original sample and in 300 patient bootstraps. Keep copies of each patient in the same fold.',
  'Estimate reference risk independently at training sizes 5,869 and 5,870. Report Monte Carlo uncertainty, coverage, width, displacement and fallback counts.'
)
writeLines(contract,file.path(out,'registry_coverage_contract.txt'))
one<-function(i){path<-file.path(scratch,sprintf('%03d.rds',i));if(file.exists(path))return(i)
 set.seed(2026110200+i);d<-gen(7337,1);pt<-cv_pair(d);bb<-numeric(300);diag<-c(pt$warnings,pt$errors,pt$fallback)
 for(b in 1:300){set.seed(2027000000+i*1000+b);w<-tabulate(sample.int(7337,7337,replace=TRUE),nbins=7337);z<-d[w>0,];z$freq<-w[w>0];q<-cv_pair(z);bb[b]<-q$estimate;diag<-diag+c(q$warnings,q$errors,q$fallback)}
 qs<-quantile(bb,c(.025,.975),names=FALSE);se<-sd(bb);ci<-data.frame(method=c('Percentile','Basic','Normal'),lower=c(qs[1],2*pt$estimate-qs[2],pt$estimate-1.96*se),upper=c(qs[2],2*pt$estimate-qs[1],pt$estimate+1.96*se))
 saveRDS(list(index=i,point=pt$estimate,bootstrap=bb,intervals=ci,warnings=diag[1],errors=diag[2],fallback=diag[3],shift=mean(bb)-pt$estimate,SD=se),path);cat('Registry-size coverage outer',i,'complete\n');i}
cl<-parallel::makePSOCKcluster(8,outfile=file.path(scratch,'workers.log'));parallel::clusterExport(cl,c('root','scratch'));invisible(parallel::clusterEvalQ(cl,{source(file.path(root,'work/reliability_core.R'));source(file.path(root,'work/fast_poisson.R'))}));parallel::clusterExport(cl,'one');invisible(parallel::parLapplyLB(cl,1:100,one));parallel::stopCluster(cl)
rr<-lapply(1:100,function(i)readRDS(file.path(scratch,sprintf('%03d.rds',i))));write.csv(do.call(rbind,lapply(rr,function(z)cbind(index=z$index,point=z$point,z$intervals))),file.path(out,'registry_coverage_intervals.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(rr,function(z)data.frame(index=z$index,point=z$point,shift=z$shift,bootstrapSD=z$SD,warnings=z$warnings,errors=z$errors,fallback=z$fallback))),file.path(out,'registry_coverage_diagnostics.csv'),row.names=FALSE)
cat('REGISTRY SIZE COVERAGE COMPLETE\n')
