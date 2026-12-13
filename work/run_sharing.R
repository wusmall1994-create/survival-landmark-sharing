run_sharing <- function(root=NULL,bundle=NULL) {
 dir.create("outputs",showWarnings=FALSE)
 dir.create("Figures",showWarnings=FALSE)
 old <- setwd("outputs")
 on.exit(setwd(old))
 script <- function(name,args=character()) {
   rc <- system2(file.path(R.home("bin"),"Rscript"),c(paste0("../work/",name,".R"),shQuote(args)))
   stopifnot(rc==0)
 }
 script("sharing")
 script("regions")
 if(!is.null(root)&&!is.null(bundle))script("release",c(root,bundle))
 invisible(read.csv("regions.csv"))
}
