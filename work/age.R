root <- Sys.getenv("PM_ROOT", unset=normalizePath("."))
source(file.path(root,"work/structured_core.R"))
base_design <- design
design <- function(z,rows,type) {
  if(type!="B36") return(base_design(z,rows,type))
  cbind(base_design(z,rows,"TV"),z[rows$i,6:11,drop=FALSE]*(rows$t>=36))
}
stopifnot(nrow(emp)==7337, sum(emp$time>36)==767)
plan <- expand.grid(beta=c(.025,.015,0,-.015,.050),
                    setting=c("Matched counts","Ordinary","Large"),stringsAsFactors=FALSE)
plan$n <- ifelse(plan$setting=="Large",25000L,7337L)
plan$cell <- seq_len(nrow(plan))
plan$reps <- 400L
base_rates <- hazard_structured(emp,cells[1,])[,seq(1,72,12)]
censor <- .0015
expected <- function(h) {
  alive <- rep(1,nrow(h))
  deaths <- 0
  for(j in 1:6) {
    rate <- h[,j]+censor
    if(j==4) risk <- sum(alive)
    if(j>=4) deaths <- deaths+sum(alive*(-expm1(-12*rate))*h[,j]/rate)
    alive <- alive*exp(-12*rate)
  }
  c(risk=risk,deaths=deaths)
}
rates <- function(i) {
  h <- base_rates
  h[,4:6] <- h[,4:6]*exp((emp$age-74)*(plan$beta[i]-.025))
  if(plan$setting[i]=="Matched counts") {
    for(k in 1:2) {
      cols <- if(k==1) 1:3 else 4:6
      target <- c(767,484)[k]
      loss <- function(scale) {
        h[,cols] <- h[,cols]*scale
        expected(h)[k]-target
      }
      h[,cols] <- h[,cols]*uniroot(loss,c(.01,20),tol=1e-10)$root
    }
  }
  h
}
run_block <- function(job) {
  i <- job$cell
  h <- rates(i)
  weights <- exp(-12*rowSums(h[,1:3]))
  weights <- weights/sum(weights)
  truth <- exp(-12*rowSums(h[,4:6]))
  n <- plan$n[i]
  total <- matrix(0,nrow(emp),3)
  stats <- list()
  for(r in job$reps) {
    set.seed(18000000L+10000L*i+r)
    index <- sample.int(nrow(emp),n,replace=TRUE)
    z <- emp[index,c("age","sex","year","hist","stage")]
    z$freq <- 1L
    z$id <- seq_len(n)
    remaining <- rexp(n)
    event <- rep(Inf,n)
    for(j in 1:6) {
      rate <- h[index,j]
      hit <- is.infinite(event) & remaining<=12*rate
      event[hit] <- 12*(j-1)+remaining[hit]/rate[hit]
      remaining <- remaining-12*rate
    }
    ct <- rexp(n,censor)
    z$time <- pmin(event,ct,72)
    z$event <- as.integer(event<=ct & event<=72)
    local <- z[z$time>36,]
    b <- make_basis(z)
    km <- km_target(z,36,36)
    fits <- list(F0=safe_fit(function()fit_pe(z,"TV",0,72,FALSE,b)),
                 B36=safe_fit(function()fit_pe(z,"B36",0,72,FALSE,b)),
                 L0=safe_fit(function()fit_pe(local,"TV",36,72,FALSE,b)))
    for(m in seq_along(fits)) {
      f <- fits[[m]]
      pred <- prediction_or_km(f,function(q)predict_pe(q,emp,36,36),nrow(emp),km)
      err <- pred$p-truth
      total[,m] <- total[,m]+err
      stats[[length(stats)+1]] <- data.frame(cell=i,rep=r,model=names(fits)[m],
        risk=nrow(local),deaths=sum(local$event),loss=sum(weights*err^2),
        failed=nzchar(f$error)||!isTRUE(f$f$converged),fallback=sum(pred$bad))
    }
  }
  list(stats=do.call(rbind,stats),total=total)
}

out <- Sys.getenv("AGE_OUT",unset="age_results")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
plan$early <- plan$late <- 1
for(i in 1:15) {
  h <- rates(i)
  plan$early[i] <- h[1,1]/base_rates[1,1]
  plan$late[i] <- h[1,4]/base_rates[1,4]/exp((emp$age[1]-74)*(plan$beta[i]-.025))
  if(i<=5) stopifnot(max(abs(expected(h)-c(767,484)))<1e-4)
}
write.csv(plan,file.path(out,"design.csv"),row.names=FALSE)
jobs <- expand.grid(cell=1:15,block=1:20)
pool <- parallel::makePSOCKcluster(as.integer(Sys.getenv("PM_CORES","9")))
parallel::clusterExport(pool,c("root","plan","rates","expected","base_rates","censor","run_block"))
parallel::clusterEvalQ(pool,{
  source(file.path(root,"work/structured_core.R"))
  NULL
})
parallel::clusterExport(pool,c("base_design","design"))
results <- list()
for(batch in 1:20) {
  todo <- lapply(1:15,function(i)list(cell=i,reps=(batch-1)*20+1:20))
  part <- parallel::parLapplyLB(pool,todo,run_block)
  for(i in 1:15) {
    if(batch==1) results[[i]] <- part[[i]] else {
      results[[i]]$stats <- rbind(results[[i]]$stats,part[[i]]$stats)
      results[[i]]$total <- results[[i]]$total+part[[i]]$total
    }
  }
  saveRDS(results,file.path(out,"private_checkpoint.rds"),compress=FALSE)
  message("Completed batch ",batch," at ",Sys.time())
}
parallel::stopCluster(pool)
write.csv(do.call(rbind,lapply(results,function(a)a$stats)),file.path(out,"paired.csv"),row.names=FALSE)
