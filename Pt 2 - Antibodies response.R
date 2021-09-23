
MFI <- read.csv("Input/MULTICOV-AB_Results.csv",h=T)
#Convert dT (Time between Infection or Vaccination 1/2) from factor to numeric
MFI[,"dT1"] <- as.numeric(as.character(MFI[,"dT1"]))
MFI[,"dT2"] <- as.numeric(as.character(MFI[,"dT2"]))
MFI[,"dTinf"] <- as.numeric(as.character(MFI[,"dTinf"]))

#Normalize MFI signal to control sample on plates, use CO 2 for IgG Detection and CO 3 for IgA

M <- MFI

#a) IgG Signal RBD WT vs RBD UK
#svg(paste("Output/Fig3/Fig3_a.svg",sep=""),5,5)
par(mfrow=c(1,1),mar=c(4,4,3,1),pty="s")
tmp <- MFI[MFI$Assay=="IgG"&M$COVID.Status%in%c("Vaccinated","Infected"),]
tmp2 <- MFI[MFI$Assay=="IgG"&MFI$COVID.Status%in%c("Vaccinated","Infected"),]



#=============
rbd.wt.uk<-tmp[tmp$COVID.Status=="Infected","Anteo.RBD.WT"]
rbd.uk<-tmp[tmp$COVID.Status=="Infected","Anteo.RBD.UK"]
rbd.wt.af<-tmp2[tmp2$COVID.Status=="Infected","Anteo.RBD.WT"]
rbd.af<-tmp2[tmp2$COVID.Status=="Infected","Anteo.RBD.ZAF"]

df_ig_infected<-data.frame(
  Variant=c(rep('UK',length(rbd.wt.uk)),rep('AF',length(rbd.af))),
  x=c(rbd.wt.uk,rbd.wt.af),
  y=c(rbd.uk,rbd.af)
)
summary(lm(y~x,df_ig_infected[df_ig_infected$Variant=="UK",]))
summary(lm(y~x,df_ig_infected[df_ig_infected$Variant=="AF",]))

#=============
rbd.wt.uk<-tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2<=0,"Anteo.RBD.WT"]
rbd.uk<-tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2<=0,"Anteo.RBD.UK"]
rbd.wt.af<-tmp2[tmp2$COVID.Status=="Vaccinated"&tmp2$dT2<=0,"Anteo.RBD.WT"]
rbd.af<-tmp2[tmp2$COVID.Status=="Vaccinated"&tmp2$dT2<=0,"Anteo.RBD.ZAF"]

df_ig_vacc1<-data.frame(
  Variant=c(rep('UK',length(rbd.wt.uk)),rep('AF',length(rbd.af))),
  x=c(rbd.wt.uk,rbd.wt.af),
  y=c(rbd.uk,rbd.af)
)
summary(lm(y~x,df_ig_vacc1[df_ig_vacc1$Variant=="UK",]))
summary(lm(y~x,df_ig_vacc1[df_ig_vacc1$Variant=="AF",]))

#=============
rbd.wt.uk<-tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2>0,"Anteo.RBD.WT"]
rbd.uk<-tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2>0,"Anteo.RBD.UK"]
rbd.wt.af<-tmp2[tmp2$COVID.Status=="Vaccinated"&tmp2$dT2>0,"Anteo.RBD.WT"]
rbd.af<-tmp2[tmp2$COVID.Status=="Vaccinated"&tmp2$dT2>0,"Anteo.RBD.ZAF"]

df_ig_vacc2<-data.frame(
  Variant=c(rep('UK',length(rbd.wt.uk)),rep('AF',length(rbd.af))),
  x=c(rbd.wt.uk,rbd.wt.af),
  y=c(rbd.uk,rbd.af)
)
summary(lm(y~x,df_ig_vacc2[df_ig_vacc2$Variant=="UK",]))
summary(lm(y~x,df_ig_vacc2[df_ig_vacc2$Variant=="AF",]))

ggplot(df_ig_vacc2, aes(x=x, y=y, color=Variant)) + 
  geom_point(size = 2) +
  scale_shape_manual(values = c(5, 16)) +
  scale_color_manual(values = c("#cc0000", "#0030b2"))+
  xlab('RBD Wild Type (normalised MFI)')+
  ylab('Nucleocaspide IgG (normalized MFI)')+
  theme_minimal() + geom_smooth(method=lm)+
  theme(legend.position = "top")


points(tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2<=0,"Anteo.RBD.WT"],
       tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2<=0,"Anteo.RBD.UK"],col=mycol[2],pch=1,lwd=1.5,cex=1)
points(tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2>0,"Anteo.RBD.WT"],
       tmp[tmp$COVID.Status=="Vaccinated"&tmp$dT2>0,"Anteo.RBD.UK"],col=mycol[3],pch=1,lwd=1.5,cex=1)
legend("topleft",c("Infected","Pre 2nd vaccination","Post 2nd vaccination"),fill=mycol)
abline(a=0,b=1,lty=2,col="gray30")
legend("bottomright",paste("Kendall's tau\n",round(cor(tmp[,"Anteo.RBD.WT"],tmp[,"Anteo.RBD.UK"],method="kendall"),3)),bty="n")
