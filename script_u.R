
library(DOSE)
library(GEOquery)
library(limma)
library(affy)
library(BiocManager)

GSE169159_raw_counts_with_genenames <- read.csv("C:/Users/pitca/Desktop/INV/GSE169159_raw_counts_with_genenames.csv", encoding="UTF-8", sep=";")

expres<-GSE169159_raw_counts_with_genenames[,1:185]

ex <- expres
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0)

expres_nor <- log2(ex)
rownames(expres_nor)<-GSE169159_raw_counts_with_genenames$gene

#Tratamiento 1 
SraRunTable <- read.csv("C:/Users/pitca/Desktop/INV/SraRunTable.txt", encoding="UTF-8")
Metadata<-SraRunTable[order(SraRunTable$GEO_Accession..exp.),]
groupsP <- as.factor(Metadata$Genotype)
fp <- factor(groupsP,levels=levels(groupsP))
paired.design = model.matrix(~ 0+groupsP)

colnames(paired.design)

# Contrast matrix Entorhinal Cortex (AEC)
contrast.matrix_t1 <- makeContrasts(
  d1vs0 = groupsPDay1- groupsPBL,
  d2vs0 = groupsPDay2- groupsPBL,
  d7vs0 = groupsPDay7- groupsPBL,
  d21vs0 = groupsPDay21- groupsPBL ,
  d23vs0 = groupsPDay22.23- groupsPBL ,
  d28vs0 = groupsPDay28-groupsPBL,
  levels = paired.design)

fit_AECvsall <- lmFit(expres_nor, paired.design)
fit.cont_AEC <- contrasts.fit(fit_AECvsall, contrast.matrix_t1)
fit.eb_AEC  <- eBayes(fit.cont_AEC)


df_d1vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,1],
                      pvalue=-log10(fit.eb_AEC$p.value[,1]))

df_d2vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,2],
                     pvalue=-log10(fit.eb_AEC$p.value[,2]))

df_d7vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,3],
                     pvalue=-log10(fit.eb_AEC$p.value[,3]))

df_d21vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,4],
                      pvalue=-log10(fit.eb_AEC$p.value[,4]))

df_d23vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,5],
                      pvalue=-log10(fit.eb_AEC$p.value[,5]))

df_d28vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,6],
                      pvalue=-log10(fit.eb_AEC$p.value[,6]))


df_d1vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d1vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,1])==FALSE && is.na(fit.eb_AEC$p.value[i,1])==FALSE){
    if (fit.eb_AEC$coefficients[i,1]>=0.2 && fit.eb_AEC$p.value[i,1]<=-log10(0.01)){
      df_d7vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,1]<=-0.2 && fit.eb_AEC$p.value[i,1]<=-log10(0.01)){
      df_d7vs0$total_contrast[i]="Down_regulated"
    }
  }

}

View(df_d1vs0)
length(df_d1vs0$genes[df_d1vs0$total_contrast=='Up_regulated'])

df_d2vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d2vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,2])==FALSE && is.na(fit.eb_AEC$p.value[i,2])==FALSE){
    if (fit.eb_AEC$coefficients[i,2]>=0.2 && fit.eb_AEC$p.value[i,2]<=-log10(0.05)){
      df_d7vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,2]<=-0.2 && fit.eb_AEC$p.value[i,2]<=-log10(0.05)){
      df_d7vs0$total_contrast[i]="Down_regulated"
    }
  }
  
}

View(df_d2vs0)
length(df_d2vs0$genes[df_d2vs0$total_contrast=='Up_regulated'])

df_d7vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d7vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,3]==FALSE) && is.na(fit.eb_AEC$p.value[i,3])==FALSE){
    if (fit.eb_AEC$coefficients[i,3]>=0.2 && fit.eb_AEC$p.value[i,3]<=-log10(0.05)){
      df_d7vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,3]<=-0.2 && fit.eb_AEC$p.value[i,3]<=-log10(0.05)){
      df_d7vs0$total_contrast[i]="Down_regulated"
    }
  }
  
}
View(df_d7vs0)


df_d21vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d21vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,4])==FALSE && is.na(fit.eb_AEC$p.value[i,4])==FALSE){
    if (fit.eb_AEC$coefficients[i,4]>=0.2 && fit.eb_AEC$p.value[i,4]<=-log10(0.01)){
      df_d21vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,4]<=-0.2 && fit.eb_AEC$p.value[i,4]<=-log10(0.01)){
      df_d21vs0$total_contrast[i]="Down_regulated"
    }
  }
  
}
View(df_d21vs0)
length(df_d23vs0$genes[df_d23vs0$total_contrast=='Up_regulated'])
length(df_d23vs0$genes[df_d23vs0$total_contrast=='Down_regulated'])

df_d23vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d23vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,5])==FALSE && is.na(fit.eb_AEC$p.value[i,5])==FALSE){
    if (fit.eb_AEC$coefficients[i,5]>=0.2 && fit.eb_AEC$p.value[i,5]<=-log10(0.05)){
      df_d23vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,5]<=-0.2 && fit.eb_AEC$p.value[i,5]<=-log10(0.05)){
      df_d23vs0$total_contrast[i]="Down_regulated"
    }
  }
  
}
View(df_d23vs0)



df_d28vs0$total_contrast<-"No_significant"

for (i in 1:nrow(df_d28vs0)){
  if(is.na(fit.eb_AEC$coefficients[i,6])==FALSE && is.na(fit.eb_AEC$p.value[i,6])==FALSE){
    if (fit.eb_AEC$coefficients[i,6]>=0.2 && fit.eb_AEC$p.value[i,6]<=-log10(0.05)){
      df_d28vs0$total_contrast[i]="Up_regulated"
    }
    if (fit.eb_AEC$coefficients[i,6]<=-0.2 && fit.eb_AEC$p.value[i,6]<=-log10(0.05)){
      df_d28vs0$total_contrast[i]="Down_regulated"
    }
  }
  
}
View(df_d28vs0)


library(DOSE)
library(org.Hs.eg.db)
library(clusterProfiler)
library(biomaRt)


# solo tienes que cambiar df_d28vs0 por alguna de las dataframe de arriba si es que quieres cambiar de dia
up<-na.omit(row.names(df_d28vs0[df_d28vs0$total_contrast=='Up_regulated',]))
universe_genes<-na.omit(row.names(df_d28vs0))

library("org.Hs.eg.db") # remember to install it if you don't have it already
up <- mapIds(org.Hs.eg.db, keys = up , keytype = "SYMBOL", column="ENSEMBL")
universe_genes2 <- mapIds(org.Hs.eg.db, keys = universe_genes , keytype = "SYMBOL", column="ENSEMBL")

up<-as.vector(na.omit(up))
universe_genes<-as.character(as.vector(na.omit(universe_genes2)))


ego <- enrichGO(gene          = up,
                universe      = universe_genes,
                keyType       = "ENSEMBL",
                OrgDb         = org.Hs.eg.db,
                minGSSize     = 5,
                maxGSSize     = 500,
                pvalueCutoff  = 0.05,
                readable      = TRUE)

dotplot(ego, showCategory = 20, title = "Enriched Pathways" )

ids<-bitr(up, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
ids_un<-bitr(universe_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
dedup_ids_un = ids[!duplicated(ids[c("ENSEMBL")]),]

kk <- enrichKEGG(gene         = ids$ENTREZID,
                 organism     = 'hsa',
                 pvalueCutoff = 0.05)
#head(kk)
dotplot(kk, showCategory = 10, title = "Enriched Pathways" )


x <- enrichDO(gene          = ids$ENTREZID,
              universe      = ids_un$ENTREZID,
              minGSSize     = 5,
              maxGSSize     = 500,
              qvalueCutoff  = 0.05,
              readable      = FALSE)

barplot(x, showCategory=20)

emapplot(kk)

edo <- enrichDGN(de)
edo <- enrichDGN(ids$ENTREZID)
edox <- setReadable(kk, OrgDb= org.Hs.eg.db, keyType ="ENTREZID" )
cnetplot(edox, categorySize="pvalue", foldChange=geneList2)

heatplot(edox,foldChange=geneList2,showCategory=10)

geneList2<-df_d28vs0$log2FoldChange[df_d28vs0$total_contrast=='Up_regulated']
names(geneList2)<-df_d28vs0$genes[df_d28vs0$total_contrast=='Up_regulated']
names(geneList2)<-mapIds(org.Hs.eg.db, keys = names(geneList2) , keytype = "SYMBOL", column="ENSEMBL")
nombres<-bitr(names(geneList2), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
names(geneList2)<-nombres$ENTREZID
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)

ASFG_graph<-ggplot(df_d28vs0, aes(x = log2FoldChange, y = pvalue, color = total_contrast)) + 
  
  geom_point()+ scale_color_manual(values=c("#033D68", "#000000","#D10404" )) +
  
  ggtitle("Expresión diferencial de genes", subtitle = "Muestras obtenidas del área de la circonvolución frontal superior de pacientes \nafectados con Alzheimer vs todas las áreas de \nlos pacientes sanos y con Alzheimer") + 
  
  labs(x = "log 2 (fold change)", y = "-log 10 (P value)", color="Tipos de Expresión") +     
  
  scale_x_continuous(limits = c(-5, 5), breaks = seq(-5, 5, by = 1)) + 
  scale_y_continuous(limits = c(0, 6), breaks = seq(0, 6, by = 1 )) +
  
  theme(
    plot.title = element_text(family = "sans", size = 11, face="bold"), 
    plot.subtitle = element_text(family = "sans", size = 11), 
    axis.text = element_text(family = "sans", size = 10), 
    axis.title = element_text(family = "sans", size = 10), 
    panel.border = element_rect(colour = "black", fill = NA, size = 1), 
    axis.ticks = element_line(colour = "black", size = 1), 
    legend.text = element_text(family = "sans", size = 11)
    
  ) +
  
  geom_hline(yintercept = 1.30, colour = "black", linetype = "dashed", size = 0.75) +
  geom_vline(xintercept = 0.2, colour = "black", linetype = "dashed", size = 0.75) +
  geom_vline(xintercept = -0.2, colour = "black", linetype = "dashed", size = 0.75) +
  
  annotate("text", x =-4, y = 2.3, label = "P = 0.05", size = 4, fontface = "bold") + 
  annotate("text", x = 1., y = 4, label = "0.2 - fold", size = 4, fontface = "bold", srt = 90) + 
  annotate("text", x = -1, y = 4, label = "-0.2 - fold", size = 4, fontface = "bold", srt = 90) 

ASFG_graph
 
GSE45042
