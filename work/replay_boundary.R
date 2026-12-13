root <- Sys.getenv("PM_ROOT",unset=normalizePath("."))
destination <- Sys.getenv("AGE_OUT",unset="age_results")
dir.create(destination,showWarnings=FALSE,recursive=TRUE)
source_dir <- Sys.getenv("PM_SOURCE_TABLES",unset="outputs")
paired <- rbind(read.csv(file.path(source_dir,"boundary36/simulation_pairs.csv")),
                read.csv(file.path(source_dir,"boundary36_controls/simulation_pairs.csv")))
replay <- function(ci) {
  g <- cells[ci,]
  hz <- hazard_structured(emp,g)
  truth <- exp(-rowSums(hz[,37:72]))
  w <- exp(-rowSums(hz[,1:36]))
  w <- w/sum(w)
  a <- paired[paired$scenario==g$trajectory,]
  a <- a[order(a$rep),]
  stopifnot(identical(a$rep,1:400))
  total <- matrix(0,nrow(emp),3)
  losses <- matrix(0,400,3)
  for(r in 1:400) {
    set.seed(2027110000+ci*100000+r)
    z <- gen_structured(g)
    cache <- file.path(root,sprintf("work/theory/structured/%02d_%05d.rds",ci,r))
    if(file.exists(cache)) {
      prior <- readRDS(cache)
      stopifnot(prior$nrisk==sum(z$time>36))
      global <- prior$predictions[,"F0_U"]
      local <- prior$predictions[,"L0_U"]
    } else {
      global <- prediction(z,emp)$p
      local <- prediction(z,emp,TRUE)$p
    }
    split <- prediction(z,emp,type="B36")
    error <- cbind(global,split$p,local)-truth
    losses[r,] <- colSums(w*error^2)
    stopifnot(max(abs(losses[r,]-unlist(a[r,c("F0","B36","L0")])))<1e-9)
    total <- total+error
  }
  mse <- colMeans(losses)
  bias2 <- colSums(w*(total/400)^2)
  data.frame(scenario=g$trajectory,model=c("F0","B36","L0"),mse=mse,
             bias2=bias2,variance=mse-bias2,replications=400)
}
pool <- parallel::makePSOCKcluster(3)
parallel::clusterExport(pool,c("root","paired","replay"))
parallel::clusterEvalQ(pool,{
  Sys.setenv(B36_WORKER="1",PM_ROOT=root)
  source(file.path(root,"work/boundary36_controls.R"))
  NULL
})
answer <- parallel::parLapplyLB(pool,c(3,4,6,1,5,7),replay)
parallel::stopCluster(pool)
write.csv(do.call(rbind,answer),file.path(destination,"boundary_components.csv"),row.names=FALSE)
