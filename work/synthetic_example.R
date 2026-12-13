root <- Sys.getenv("PM_DEMO_ROOT",unset=normalizePath("."))
source(file.path(root,"work/mechanism_core.R"))
source(file.path(root,"work/fast_poisson.R"))
base_design <- design
design <- function(z,rows,type) {
  if(type!="B36") return(base_design(z,rows,type))
  cbind(base_design(z,rows,"TV"),z[rows$i,6:11,drop=FALSE]*(rows$t>=36))
}
set.seed(20261212)
n <- 3000L
d <- data.frame(id=seq_len(n),freq=1L,age=sample(40:85,n,TRUE),
  year=sample(2004:2014,n,TRUE),sex=sample(c("Male","Female"),n,TRUE),
  hist=sample(as.character(9050:9053),n,TRUE),
  stage=sample(c("Localized","Regional","Distant","Unknown"),n,TRUE))
before <- .035*exp(.025*(d$age-65)+.6*(d$stage=="Distant"))
after <- .022*exp(.010*(d$age-65)-.2*(d$stage=="Distant"))
threshold <- rexp(n)
death <- ifelse(threshold<=36*before,threshold/before,36+(threshold-36*before)/after)
d$time <- pmin(death,72)
d$event <- as.integer(death<=72)
train <- d[1:2000,]
test <- subset(d,id>2000 & time>36)
basis <- make_basis(train)
km <- km_target(train,36,36)
score <- function(name) {
  start <- if(name=="L0") 36 else 0
  family <- if(name=="B36") "B36" else "TV"
  fit <- safe_fit(function()fit_pe(train[train$time>start,],family,start,72,FALSE,basis))
  q <- prediction_or_km(fit,function(f)predict_pe(f,test,36,36),nrow(test),km)
  stopifnot(!any(q$bad))
  mean((1-test$event-q$p)^2)
}
loss <- sapply(c("F0","B36","L0"),score)
print(loss)
print(c(first=unname(loss[1]-loss[2]),second=unname(loss[2]-loss[3]),
        overall=unname(loss[1]-loss[3])))
