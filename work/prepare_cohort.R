root<-normalizePath(Sys.getenv('PM_PROJECT_ROOT','.'),mustWork=TRUE)
source_csv<-Sys.getenv('PM_SOURCE_CSV')
if(!nzchar(source_csv)||!file.exists(source_csv))stop('Set PM_SOURCE_CSV to the authorized labeled SEER export')
dir.create(file.path(root,'work'),recursive=TRUE,showWarnings=FALSE)
x<-read.csv(source_csv,check.names=FALSE,colClasses='character')
seqn<-suppressWarnings(as.numeric(sub(' .*','',gsub('(st|nd|rd|th)','',x[['Sequence number']]))));seqn[is.na(seqn)]<-0
x$original_order<-seq_len(nrow(x));x<-x[order(x[['Patient ID']],as.numeric(x[['Year of diagnosis']]),seqn,x$original_order),];x<-x[!duplicated(x[['Patient ID']]),]
t<-suppressWarnings(as.numeric(x[['Survival months']]))+.5
valid<-!is.na(t)&t<9999&!x[['Type of Reporting Source']]%in%c('Death certificate only','Autopsy only');x<-x[valid,];t<-t[valid]
st<-x[['Combined Summary Stage with Expanded Regional Codes (2004+)']]
d<-data.frame(id=x[['Patient ID']],year=as.numeric(x[['Year of diagnosis']]),age=as.numeric(gsub('[^0-9]','',x[['Age recode with single ages and 90+']])),sex=factor(x[['Sex']]),hist=factor(substr(x[['ICD-O-3 Hist/behav, malignant']],1,4),levels=c('9052','9050','9051','9053')),stage=factor(ifelse(grepl('^Localized',st),'Localized',ifelse(grepl('^Regional',st),'Regional',ifelse(grepl('^Distant',st),'Distant','Unknown')))),time=t,event=as.integer(x[['Vital status recode (study cutoff used)']]=='Dead'),confirm=x[['Diagnostic Confirmation']])
d$path<-d$confirm=='Positive histology';d$micro<-d$path|d$confirm%in%c('Positive exfoliative cytology, no positive histology','Positive microscopic confirm, method not specified')
common<-d[d$year<=2014,]
saveRDS(list(d=d,common=common,target=common),file.path(root,'work/analysis_data.rds'))
cat('Prepared',nrow(common),'primary and',sum(d$year<=2017),'extended patients\n')
