root <- Sys.getenv("PM_ROOT",unset=normalizePath("."))
source(file.path(root,"work/structured_core.R"))
base_design <- design
design <- function(z,rows,type) {
  if(type!="B36") return(base_design(z,rows,type))
  old <- base_design(z,rows,"TV")
  cbind(old,z[rows$i,6:11,drop=FALSE]*as.numeric(rows$t>=36))
}
prediction <- function(z,target,local=FALSE,type="TV"){
  train <- if(local) z[z$time>36,] else z
  fit <- safe_fit(function() fit_pe(train,type,if(local) 36 else 0,72,FALSE,make_basis(z)))
  q <- prediction_or_km(fit,function(f) predict_pe(f,target,36,36),nrow(target),km_target(z,36,36))
  list(p=q$p,fallback=sum(q$bad))
}
out <- file.path(root,"outputs/boundary36_controls")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
if(Sys.getenv("B36_WORKER")!="1"){
  folds <- list()
  for(r in 1:5){
    set.seed(20261023+100*r)
    fold <- sample(rep(1:5,length.out=nrow(emp)))
    for(k in 1:5){
      z <- emp[fold!=k,]; train <- landmark_data(z,3); v <- landmark_data(emp[fold==k,],3)
      w <- cw(train,v)*v$freq
      pred <- list(F0=prediction(z,v),B36=prediction(z,v,type="B36"),L0=prediction(z,v,TRUE))
      folds[[length(folds)+1]] <- data.frame(rep=r,fold=k,model=names(pred),n=sum(v$freq),loss=sapply(pred,function(q)sum(w*((1-v$e)-q$p)^2)),fallback=sapply(pred, function(q)q$fallback))
    }
  }
  write.csv(do.call(rbind,folds),file.path(out,"registry_folds.csv"),row.names=FALSE)
  jobs <- expand.grid(cell=c(1,5,7),r=1:400)
  Sys.setenv(B36_WORKER="1")
  cl <- parallel::makePSOCKcluster(6)
  parallel::clusterExport(cl,c("root","jobs"))
  parallel::clusterEvalQ(cl,source(file.path(root,"work/boundary36_controls.R")))
  res <- parallel::parLapplyLB(cl,seq_len(nrow(jobs)),function(i){
    ci <- jobs$cell[i]; r <- jobs$r[i]; g <- cells[ci,]
    set.seed(2027110000+ci*100000+r); z <- gen_structured(g)
    hz <- hazard_structured(emp,g); w <- exp(-rowSums(hz[,1:36])); w <- w/sum(w)
    truth <- exp(-rowSums(hz[,37:72]))
    q <- prediction(z,emp,type="B36")
    cache <- file.path(root,sprintf("work/theory/structured/%02d_%05d.rds",ci,r))
    prior <- if(file.exists(cache)) readRDS(cache) else fit_structured(z,g)
    stopifnot(prior$nrisk==sum(z$time>36))
    data.frame(scenario=g$trajectory,rep=r,F0=unname(prior$MSE["F0_U"]),B36=sum(w*(truth-q$p)^2),L0=unname(prior$MSE["L0_U"]),fallback=q$fallback)
  })
  parallel::stopCluster(cl)
  write.csv(do.call(rbind,res),file.path(out,"simulation_pairs.csv"),row.names=FALSE)
}

