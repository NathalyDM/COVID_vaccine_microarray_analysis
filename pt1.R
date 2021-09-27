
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



df_d23vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,4],
                      pvalue=-log10(fit.eb_AEC$p.value[,4]))

df_d28vs0<-data.frame(genes=row.names(fit.eb_AEC), log2FoldChange=fit.eb_AEC$coefficients[,5],
                      pvalue=-log10(fit.eb_AEC$p.value[,5]))

dataframe <- function(df_d7vs0) {
  cutoff=0.5
  for (i in 1:nrow(df_d7vs0)){
    if(is.na(df_d7vs0$log2FoldChange[i])==FALSE && is.na(df_d7vs0$pvalue[i])==FALSE){
      if (df_d7vs0$log2FoldChange[i]>=cutoff && df_d7vs0$pvalue[i]<=-log10(0.05)){
        df_d7vs0$total_contrast[i]="Up_regulated"
      }
      if (df_d7vs0$log2FoldChange[i]<=-cutoff && df_d7vs0$pvalue[i]<=-log10(0.05)){
        df_d7vs0$total_contrast[i]="Down_regulated"
      }
    }
    
  }
  return(df_d7vs0)
}

df_d1vs0$total_contrast<-"No_significant"
df_d1vs0<-dataframe(df_d1vs0)
length(df_d1vs0$genes[df_d1vs0$total_contrast=='Up_regulated'])

df_d2vs0$total_contrast<-"No_significant"
df_d2vs0<-dataframe(df_d2vs0)
length(df_d2vs0$genes[df_d2vs0$total_contrast=='Up_regulated'])

df_d7vs0$total_contrast<-"No_significant"
df_d7vs0<-dataframe(df_d7vs0)
length(df_d7vs0$genes[df_d7vs0$total_contrast=='Up_regulated'])

df_d23vs0$total_contrast<-"No_significant"
df_d23vs0<-dataframe(df_d23vs0)
length(df_d23vs0$genes[df_d23vs0$total_contrast=='Up_regulated'])

df_d28vs0$total_contrast<-"No_significant"
df_d28vs0<-dataframe(df_d28vs0)
length(df_d28vs0$genes[df_d28vs0$total_contrast=='Up_regulated'])

library(DOSE)
library(org.Hs.eg.db)
library(clusterProfiler)
library(biomaRt)
library(berryFunctions)

# solo tienes que cambiar df_d28vs0 por alguna de las dataframe de arriba si es que quieres cambiar de dia


library("org.Hs.eg.db") # remember to install it if you don't have it already

enriquecimiento_re <- function(df_d7vs0){
  up<-na.omit(row.names(df_d7vs0[df_d7vs0$total_contrast=='Up_regulated',]))
  universe_genes<-na.omit(row.names(df_d7vs0))
  
  up <- mapIds(org.Hs.eg.db, keys = up , keytype = "SYMBOL", column="ENSEMBL")
  universe_genes2 <- mapIds(org.Hs.eg.db, keys = universe_genes , keytype = "SYMBOL", column="ENSEMBL")
  
  up<-as.vector(na.omit(up))
  universe_genes<-as.character(as.vector(na.omit(universe_genes2)))
  
  ids<-bitr(up, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
  ids_un<-bitr(universe_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
  dedup_ids_un = ids[!duplicated(ids[c("ENSEMBL")]),]
  
  geneList2<-df_d7vs0$log2FoldChange[df_d7vs0$total_contrast=='Up_regulated']
  names(geneList2)<-df_d7vs0$genes[df_d7vs0$total_contrast=='Up_regulated']
  names(geneList2)<-mapIds(org.Hs.eg.db, keys = names(geneList2) , keytype = "SYMBOL", column="ENSEMBL")
  nombres<-bitr(names(geneList2), fromType = "ENSEMBL", toType = "ENTREZID", OrgDb=org.Hs.eg.db)
  names(geneList2)<-nombres$ENTREZID
  
  ego <- enrichGO(gene          = up,
                  universe      = universe_genes,
                  keyType       = "ENSEMBL",
                  OrgDb         = org.Hs.eg.db,
                  minGSSize     = 5,
                  maxGSSize     = 500,
                  pvalueCutoff  = 0.05,
                  readable      = TRUE)
  enriquecimiento<-c()
  if (is.error(dotplot(ego, showCategory = 20, title = "Enriched Pathways" ))==FALSE){
    enriquecimiento$GO<-dotplot(ego, showCategory = 20, title = "Enriched Pathways" )
  }
  

  kk <- enrichKEGG(gene         = ids$ENTREZID,
                   organism     = 'hsa',
                   pvalueCutoff = 0.05)
  #head(kk)
  
  
  x <- enrichDO(gene          = ids$ENTREZID,
                universe      = ids_un$ENTREZID,
                minGSSize     = 5,
                maxGSSize     = 500,
                qvalueCutoff  = 0.05,
                readable      = FALSE)
  
  edox <- setReadable(kk, OrgDb= org.Hs.eg.db, keyType ="ENTREZID" )
  if (is.error(heatplot(edox,foldChange=geneList2,showCategory=10))==FALSE){
    enriquecimiento$KEGG<-heatplot(edox,foldChange=geneList2,showCategory=10)  
  }
  
  edox <- setReadable(x, OrgDb= org.Hs.eg.db, keyType ="ENTREZID" )
  if (is.error(heatplot(edox,foldChange=geneList2,showCategory=10))==FALSE){
    enriquecimiento$DISEASE<-heatplot(edox,foldChange=geneList2,showCategory=10)  
  }  
  
  return(enriquecimiento)
}

enriquecimiento_1<-enriquecimiento_re(df_d1vs0)
enriquecimiento_2<-enriquecimiento_re(df_d2vs0)
enriquecimiento_7<-enriquecimiento_re(df_d7vs0)
enriquecimiento_23<-enriquecimiento_re(df_d23vs0)
enriquecimiento_28<-enriquecimiento_re(df_d28vs0)

#===


enriquecimiento_1$GO
enriquecimiento_2$KEGG
enriquecimiento_2$DISEASE


genes_disease<-c('BPI','BRINP3','C4B','CCL2','CCL20','DEFA3','DEFB1',
  'ELANE','GLT6D1','HTN3','LTF','MMP7','MPO','PROM1','KLK4',
  'LCN2','AGTR2','CCL15','CCL22','CTSG','CXCL10',
  'IL22','LY96','MC3R','MRC1','CCL11','CTSE','CRISP3',
  'GCG','PPY','PRSS1','AVPR1A','AVPR1B','BDNF','BSX',
  'CSMD3','DLX2','DRD1','EIF1AY','GABBR2','GH1','ID4',
  'NTS','PCDH19','SSTR5','TMEM47','TPH2','G6PC2','KCNJ3','KCNJ6'
  )

genes_inflamation<-c('BPI','C4B','CCL2','CCL11','CCL15','CCL22','CCL20','CTSG','DEFA3',
                     'ELANE','HTN3','LTF','LCN2','AGTR2','CXCL10',
                     'IL22','LY96','CRISP3','BDNF')
genes_vascular<-c('BRINP3','AVPR1A','GCG','AVPR1B','GH1','NTS')
# BPI (Bactericidal Permeability Increasing Protein) It is associated with human neutrophil granules and has antimicrobial activity against gram-negative organisms.
# 
gene_interest<-genes_inflamation

heatplot<- function(gene_interest){
  dia1=df_d1vs0$log2FoldChange[df_d1vs0$genes %in% gene_interest]
  dia2=df_d2vs0$log2FoldChange[df_d2vs0$genes %in% gene_interest] 
  dia7=df_d7vs0$log2FoldChange[df_d7vs0$genes %in% gene_interest] 
  dia23=df_d23vs0$log2FoldChange[df_d23vs0$genes %in% gene_interest]
  dia28=df_d28vs0$log2FoldChange[df_d28vs0$genes %in% gene_interest]
  data_heatplot<-data.frame(GENES=rep(gene_interest,5), 
                            dia=rep(c("1","2","7","23","28"),each=length(gene_interest)), 
                            Fold2Change=c(dia1,dia2,dia7,dia23,dia28)
           )
  return(data_heatplot)
}

df1<-heatplot(genes_inflamation)
df1
library(ggplot2)
p <- ggplot(df1, aes(dia, GENES, fill = Fold2Change))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red",mid = "blue",  name="Fold\nChange") +
  ylab('Up Regulated Genes')+
  xlab('Time after vaccination (days)')+
  theme_minimal()
p


df1<-heatplot(genes_vascular)
df1
library(ggplot2)
q <- ggplot(df1, aes(dia, GENES, fill = Fold2Change))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red",mid = "blue",  name="Fold\nChange") +
  ylab('Up Regulated Genes')+
  xlab('Time after vaccination (days)')+
  theme_minimal()
q
