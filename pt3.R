df_x<-read.csv('final_csv.csv')

library(survival)
library(ranger)
library(ggplot2)
library(dplyr)
library(ggfortify)
library(survminer)
df_x$treat<-as.factor(df_x$treat)
df_x$day_cox<-as.numeric(as.character(df_x$day_cox))
km_trt_fit <- survdiff(Surv(day_cox, mut) ~ treat, data=df_x)
km_trt_fit
ggsurvplot(km_trt_fit, data=df_x, pval=TRUE)

summary(km_trt_fit)$table

km_trt_fit <- survfit(Surv(day_cox, mut) ~ gen , data=df_x)
ggsurvplot(km_trt_fit, data=df_x, conf.int=TRUE, pval=TRUE, 
           legend.labs=c("Treatment 1", "Treatment 2","Treatment 3"), legend.title="Type Treatment",  
           palette=c("blue", "red",'black'), 
           title="Kaplan-Meier Curve for SARS-CoV-2 Mutations during Antiviral Treatment", 
           )
ggsurvplot(sfit, conf.int=TRUE, pval=TRUE, risk.table=TRUE, 
           legend.labs=c("Male", "Female"), legend.title="Sex",  
           palette=c("dodgerblue2", "orchid2"), 
           title="Kaplan-Meier Curve for Lung Cancer Survival", 
           risk.table.height=.15)

df_x$gen<-df_x$nombres
df_x$gen<-as.factor(df_x$gen)
levels(df_x$gen)
levels(df_x$gen)<-c('E','M','N','ORFab','ORFab','ORFab','ORFab','ORFab',
                               'ORFab','ORFab','ORFab','ORFab','ORFab','ORFab',
                               'ORFab','ORFab','ORF8','S')
levels(df_x$gen)<-c('E','M','N','ORF','ORF','S')
cox <- coxph(Surv(day_cox, mut) ~ treat, data=df_x)
summary(cox)
ggforest(cox, data=df_x)
