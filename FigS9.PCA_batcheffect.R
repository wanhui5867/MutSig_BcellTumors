#### ============= Evaluation of batch effects ================= ######
## Goal: evluation about batch effects, mainly data source (different calling methods)
## Plan: 1. PCA analysis on signature exposure and show the data source
##       2. Same DL samples from different papers
## Date: 2026/09/17
####=============================================================#####


library(tidyverse)
library(ggfortify)# autoplot
library(vegan) # PERmanovar

setwd('/Users/hui.wan/Library/CloudStorage/OneDrive-KarolinskaInstitutet/Documents/Project/Kataegis1260_2026/')
outdir = 'Results/Revision1/BatchEffect/'
dir.create(outdir, recursive = T)
plot_file = paste0(outdir, 'plot.pptx')

#+++++++++++++++ 1. PCA analysis ++++++++++++++++++#
df_all = read_tsv('0.data/Sample_information.xls') 
df_sig = read_tsv('0.data/Signature_exposure.pct.tsv')
names(df_sig) = str_remove(names(df_sig), 'Sig ')

col_source = structure(brewer.pal(9,'Paired'), names = unique(df_all$Source))

# use pct matrix
df_sbs.pct = df_sig %>% select(Sample, starts_with('S')) %>% column_to_rownames('Sample')
df_dbs.pct = df_sig %>% select(Sample, starts_with('D')) %>% column_to_rownames('Sample')
df_id.pct =  df_sig %>% select(Sample, starts_with('ID')) %>% column_to_rownames('Sample')


# Choos one df_sig_mat.pct -----------------

# Run if performed on All
df_sig_mat.pct = df_sbs.pct 
df_sig_mat.pct = df_dbs.pct
df_sig_mat.pct = df_id.pct

# Run if performed on DLBCLs
DL.samples = df_all %>% filter(Disease == 'DLBCL') %>% pull(Sample)
df_sig_mat.pct = df_sbs.pct[DL.samples,]
df_sig_mat.pct = df_dbs.pct[DL.samples,]
# df_sig_mat.pct = df_id.pct[DL.samples,] 
df_sig_mat.pct = df_id.pct[df_all %>% filter(Disease == 'DLBCL', ! Source %in% c('Dreval_2023', 'Thomas_2023')) %>% pull(Sample),] # no indels from Ryan's dataset

# Run if performed on FLs
FL.samples = df_all %>% filter(Disease == 'FL') %>% pull(Sample)
df_sig_mat.pct = df_sbs.pct[FL.samples,]
df_sig_mat.pct = df_dbs.pct[FL.samples,]
df_sig_mat.pct = df_id.pct[df_all %>% filter(Disease == 'FL', ! Source %in% c('Dreval_2023', 'Thomas_2023')) %>% pull(Sample),] 


# PCA analysis -----------------
df_sig_mat.pct = as.matrix(df_sig_mat.pct)
df_sig_mat.pct[is.infinite(df_sig_mat.pct)] = 0
df_sig_mat.pct[is.na(df_sig_mat.pct)] = 0

pca_res <- prcomp(df_sig_mat.pct, center = TRUE, scale. = F)
summary(pca_res)
pca_var <- pca_res$sdev^2 / sum(pca_res$sdev^2)
pca_var[1:5]
loadings <- pca_res$rotation
for(i in 1:5){ 
  cat("\nPC", i, "\n")
  print(
    sort(loadings[,i], decreasing = TRUE)
  )
}

metadata_pca = df_all %>% select(Sample, Disease, Subtype, Source) %>% column_to_rownames('Sample')
table(metadata_pca$Disease, metadata_pca$Source)

# plot ------------------
# All PCA
pca.PC1_PC2 = autoplot(pca_res, data = metadata_pca , shape = 'Disease', colour = 'Source') +
  theme_bw(base_size =  10) + scale_color_manual(values = col_source)

eoffice::topptx(pca.PC1_PC2,filename = plot_file, w = 6, h = 4 ,append = T, title = 'ID_all' )
eoffice::topptx(pca.PC1_PC2,filename = plot_file, w = 6, h = 4 ,append = T, title = 'DBS_all' )
eoffice::topptx(pca.PC1_PC2,filename = plot_file, w = 6, h = 4 ,append = T, title = 'SBS_all' )


pca.PC1_PC3 = autoplot(pca_res, data = metadata_pca , x = 1, y = 3,shape = 'Disease', color = 'Source') +
  theme_bw(base_size =  10) + 
  # scale_color_manual(values = col_disease) +
  scale_color_manual(values = col_source) 
eoffice::topptx(pca.PC1_PC3,filename = plot_file, w = 6, h = 4 ,append = T, title = 'ID_all' )
eoffice::topptx(pca.PC1_PC3,filename = plot_file, w = 6, h = 4 ,append = T, title = 'DBS_all' )
eoffice::topptx(pca.PC1_PC3,filename = plot_file, w = 6, h = 4 ,append = T, title = 'SBS_all' )

# Permanovar
sig_dist <- dist( df_sig_mat.pct, method = "euclidean" )
par = adonis2( sig_dist ~ Source ,   data = metadata_pca,   permutations = 999 ) #  all_SBS: Source R2=0.092 pr=0.001; dbs: 0.04367; ID: 0.14998 
par.2 = adonis2( sig_dist ~ Subtype + Source ,   data = metadata_pca,   permutations = 999 ) #  all_SBS: Source R2=0.0709 pr=0.001;
# DL PCA -------
metadata_pca =  metadata_pca[DL.samples, ]
# metadata_pca =  metadata_pca[df_all %>% filter(Disease == 'DLBCL', ! Source %in% c('Dreval_2023', 'Thomas_2023')) %>% pull(Sample), ] # indel
pca.PC1_PC2 = autoplot(pca_res, data = metadata_pca , colour = 'Source')  +  theme_bw(base_size =  10)  + scale_color_manual(values = col_source)
eoffice::topptx(pca.PC1_PC2,filename = plot_file, w = 6, h = 4 ,append = T, title = 'ID_DL' )
pca.PC1_PC3 = autoplot(pca_res, data = metadata_pca , x = 1, y = 3, colour = 'Source')   +  theme_bw(base_size = 10)  + scale_color_manual(values = col_source)
eoffice::topptx(pca.PC1_PC3,filename = plot_file, w = 6, h = 4 ,append = T, title = 'ID_DL' )

# Permanovar 
sig_dist <- dist( df_sig_mat.pct, method = "euclidean" )

par.dl = adonis2( sig_dist ~ Source ,   data = metadata_pca,   permutations = 999 ) #SBS: R2=0.056 Pr=0.001; DBS: R2=0.068 Pr = 0.001; Indel: R2=0.364 0.001
par.dl2 = adonis2( sig_dist ~ Subtype + Source  ,   data = metadata_pca,   permutations = 999 ) #R2=0.033 Pr=0.001; DBS: R2=0.048 Pr = 0.001;  Indel: R2=0.337 0.001 


# FL PCA ---------- 
metadata_pca =  metadata_pca[FL.samples, ]
pca.PC1_PC2 = autoplot(pca_res, data = metadata_pca , colour = 'Source')  +  theme_bw(base_size =  10)  +scale_color_manual(values = col_source)
eoffice::topptx(pca.PC1_PC2,filename = plot_file, w = 6, h = 4 ,append = T, title = 'SBS_FL' )
pca.PC1_PC3 = autoplot(pca_res, data = metadata_pca , x = 1, y = 3, colour = 'Source')   +  theme_bw(base_size =  10)  + scale_color_manual(values = col_source)
eoffice::topptx(pca.PC1_PC3,filename = plot_file, w = 6, h = 4 ,append = T, title = 'SBS_FL' )

# Permanovar 
sig_dist <- dist( df_sig_mat.pct, method = "euclidean" )

par.fl = adonis2( sig_dist ~ Source ,   data = metadata_pca,   permutations = 999 ) #SBS: R2=0.12 Pr=0.001; DBS: R2=X Pr = 0.001; Indel: R2=X 0.001
par.fl2 = adonis2( sig_dist ~ Subtype + Source  ,   data = metadata_pca,   permutations = 999 ) #R

#+++++++++++++++ 2. Sig_Ext among  same DLs (Not Used) ++++++++++++++++++#
# 1）Laura 73 
DL.laura = read_tsv('0.data/validation_cohort/2022_DLBCL_SuperEnhancer_Nature/DL_n73.wgs.txt') 
n_distinct(DL.laura$Sample)

# 2) ICGC 
DL.icgc = read_tsv('~/OneDrive - Karolinska Institutet/Mac/Project/Kataegis/0.data/2_ICGC/BNHL/forSigProfile/ICGC_DLBCL.wgs.txt') 
n_distinct(DL.icgc$Sample) # 72

# 3) Arthur_2018 
DL.arthur = read_tsv('~/OneDrive - Karolinska Institutet/Mac/Project/Kataegis/0.data/2018_DLBCL_NatCom//forSigProfile//2018_DLBCL_NatCom_n153.wgs.txt') 
n_distinct(DL.arthur$Sample) # 152

intersect(unique(DL.icgc$Sample), unique(DL.laura$Sample)) #0
intersect(unique(DL.laura$Sample), unique(DL.arthur$Sample)) # 73
intersect(unique(DL.icgc$Sample), unique(DL.arthur$Sample)) # 41

# TEST1: 73 DLs
cohort.DL.1 = intersect(unique(DL.laura$Sample), unique(DL.arthur$Sample)) # 73
DL.arthur.n73 = DL.arthur %>% filter(Sample %in% cohort.DL.1) 
write_tsv(DL.arthur.n73, '0.data/validation_cohort/DL_n73.Arthur2018.wgs.txt')

# Test2: 41 DLs
cohort.DL.2 = intersect(unique(DL.icgc$Sample), unique(DL.arthur$Sample)) # 41
DL.arthur.n41 = DL.arthur %>% filter(Sample %in% cohort.DL.2) 
write_tsv(DL.arthur.n41, '0.data/validation_cohort/DL_n41.Arthur2018.wgs.txt')

ICGC.n41 = DL.icgc %>% filter(Sample %in% cohort.DL.2)
write_tsv(ICGC.n41, '0.data/validation_cohort/DL_n41.ICGC.wgs.txt')


# 1. compare: mut number 
sum_n41 = ICGC.n41 %>% group_by(Sample , mut_type) %>% summarise(N_mut_ICGC = n()) %>% 
  left_join(DL.arthur.n41 %>% group_by(Sample , mut_type) %>% summarise(N_mut_Arthur2018 = n()) )

ggstripchart()

#+++++++++++++++ 3. Sig_Ext distribution on different cohort ++++++++++++++++++#
id_sig_pct = df_sig |> select(Sample, starts_with('Sig ID')) |> 
  gather(Signature, exp_pct, -Sample) |> 
  left_join(phe |> select(Sample, Disease, Source)) |> 
  mutate(Disease = factor(Disease, levels = order_disease))

ggboxplot(id_sig_pct |> filter(Disease != 'un-BNHL'),
          x = 'Disease', y = 'exp_pct', fill = 'Source', facet.by = 'Signature', palette  = col_source, 
          outlier.shape = NA, scale = 'free', space = 'free')
eoffice::topptx(last_plot(),filename = plot_file, w = 6, h = 3 ,append = T, title = 'ID cohort' )
