r=read.csv('sharing.csv')
stopifnot(nrow(r)==28800)
s=do.call(rbind,lapply(split(r,interaction(r$type,r$a,r$events,r$t,drop=T)),function(d){
 a=d[,7:16];m=colMeans(a);best=which.min(m[1:8]);z=as.matrix(a)-a[[best]]
 k=switch(d$type[1],A=2,S=3,AS=4)
 g=a$All-a[[k]]
 se=function(x)sd(x)/sqrt(length(x))
 data.frame(d[1,1:5],risk=mean(d$risk),deaths=mean(d$deaths),t(m),best=names(m)[best],fullSE=se(a$F0-a$All),gain=mean(g),mcse=se(g),SelectGap=mean(z[,9]),TuneGap=mean(z[,10]),seSelect=se(z[,9]),seTune=se(z[,10]),t(setNames(sapply(1:8,function(j)mean(if(j<=5)d$choice==j else d$lambda==j)),paste0('freq',1:8))))
}))
write.csv(s,'regions.csv',row.names=FALSE)
print(subset(s,type=='AS'&events==100,select=c(t,a,F0,AHS,All,Select,Tune,gain,mcse)))
print(table(s$best))

png('../Figures/Figure7.png',width=2160,height=1320,res=300)
par(mar=c(3,5,2,1),family='sans',las=1)
plot.new();plot.window(c(.4,5.6),c(.3,10.2))
for(i in 1:3)for(j in 1:3)for(k in 1:4){
 d=subset(s,type==c('A','S','AS')[i]&events==c(100,400,800)[j]&a==c(0,.2,.4,.8)[k]&t==36)
 y=10-j-(i-1)*3.25
 h=1000*(d$F0-d$All)
 rect(k+.52,y-.46,k+1.48,y+.46,col=if(h<0)'#FAD6B8' else if(h<1)'#D4EDE9' else if(h<5)'#77C7BC' else '#106463',border=NA)
 text(k+1,y,paste0(sprintf('%+.2f',h),if(abs(h)<1960*d$fullSE)'*' else ''),cex=.82,col=if(h>=5)'white' else '#152D3E')
 if(k==1)text(1,y,d$events,cex=.78)
 if(j==1&&k==1)text(.45,y-1,c('Age','Stage','Both')[i],adj=1,xpd=NA,font=2,cex=.82)
}
text(1:5,9.9,c('Deaths','0','0.2','0.4','0.8'),font=2,cex=.86)
mtext('Decrease in log hazard coefficient at month 36',1,line=1,cex=.86)
dev.off()

