out <- Sys.getenv("AGE_OUT",unset="age_results")
plan <- read.csv(file.path(out,"design.csv"))
results <- readRDS(file.path(out,"private_checkpoint.rds"))
root <- Sys.getenv("PM_ROOT",unset=normalizePath("."))
source(file.path(root,"work/structured_core.R"))
base_rates <- hazard_structured(emp,cells[1,])[,1:3*12]
component_rows <- list()
contrast_rows <- list()
for(i in seq_len(nrow(plan))) {
  z <- results[[i]]$stats
  count <- plan$reps[i]
  stopifnot(nrow(z)==3*count,all(table(z$rep,z$model)==1))
  weights <- exp(-12*rowSums(base_rates)*plan$early[i])
  weights <- weights/sum(weights)
  labels <- c("F0","B36","L0")
  loss <- sapply(labels,function(m)z$loss[z$model==m])
  bias2 <- colSums(weights*(results[[i]]$total/count)^2)
  variance <- colMeans(loss)-bias2
  stopifnot(all(variance>=0))
  model <- data.frame(cell=i,model=labels,risk=mean(z$risk),deaths=mean(z$deaths),
    mse=colMeans(loss),bias2=bias2,variance=variance,
    corrected_bias2=bias2-variance/(count-1),unbiased_variance=variance*count/(count-1),
    failures=sapply(labels,function(m)sum(z$failed[z$model==m])),
    fallback=sapply(labels,function(m)sum(z$fallback[z$model==m])),
    fits=count,requests=count*nrow(emp))
  component_rows[[i]] <- model
  for(pair in list(c(1,2),c(2,3),c(1,3))) {
    a <- pair[1]
    b <- pair[2]
    delta <- loss[,a]-loss[,b]
    reduction <- bias2[a]-bias2[b]
    cost <- variance[b]-variance[a]
    stopifnot(abs(mean(delta)-reduction+cost)<1e-12)
    contrast_rows[[length(contrast_rows)+1]] <- data.frame(plan[i,],risk=mean(z$risk),
      deaths=mean(z$deaths),from=labels[a],to=labels[b],gain=mean(delta),
      mcse=sd(delta)/sqrt(count),bias_reduction=reduction,variance_cost=cost)
  }
}
write.csv(do.call(rbind,component_rows),file.path(out,"components.csv"),row.names=FALSE)
write.csv(do.call(rbind,contrast_rows),file.path(out,"contrasts.csv"),row.names=FALSE)
