# [Aim]: to evoluate robustness of extracted signatures
setwd('~/OneDrive - Karolinska Institutet/Documents/Project/Kataegis1260_2026/')
source('_Script/Functions_for_mutsig.R')
# =============== Step 1: subtype-sepecitic sampling bootstrap ===============
library(tidyverse)
set.seed(260707)
n.iter <- 100

metadata <- read_tsv('0.data/Sample_information.xls') %>% select(Sample, Disease, Subtype)


bootstrap_subtype <- function(metadata,  prop=0.8,   replace=FALSE){
  
  metadata %>%
    group_by(Subtype) %>%
    sample_n(
      size=floor(n()*prop),
      replace=replace
    ) %>%
    ungroup() 
  
}

dir.create('1_Signature/Bootstrap/')
for (i in 1:n.iter) {
  sam_list = bootstrap_subtype(metadata) %>% pull(Sample)
  write_lines(c("Sample", sam_list), file = paste0('1_Signature/Bootstrap/Bootstrap_', i, '.list'))
}

# =============== Step 2:  SigProfileExtract for each bootstrap ===============
# in Dardel to run SigProfileExtract and SigProfileExtract
# output: 1_Signature/Bootstrap/_Results 



# =============== Step3: Evalutaion - cosine similariy: Bootstrap sigs vs Original sigs ==============

# read bootstrap signatures ---
sbs_og = read_tsv('_Ref/ourSBS-noKatageis.tsv') 

sig_files <- list.files(pattern = "\\.SBS96_S13_Signatures.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK/' )

sbs_bs <- sig_files %>%
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(MutationsType = MutationType))

#++++++++++++ 3.1 cosine similarity +++++++++++++++++
cosin_df <- map(sbs_bs, ~ mycosin(.x, sbs_og))
plot_file = '1_Signature/Bootstrap/result.pptx'

# Method1：matching with the highest cosine similarity （Not USED, Choosed method2）
# cosin_best <- map_df(
#   cosin_df,
#   ~ .x %>%
#     pivot_longer(-Signature, names_to = "Bootstrap_sig", values_to = "cosine") %>%
#     group_by(Bootstrap_sig) %>%
#     slice_max(cosine, n = 1, with_ties = FALSE) %>%
#     ungroup(),
#   .id = "Bootstrap"
# )
# write_tsv(cosin_best, '1_Signature/Bootstrap/SBS96_K16.bestmatched.cosine.tsv')


# Method2：Hungarian matching to avoid reduplication
library(clue)
match_hung <- function(cosin_df){
  
  mat <- as.matrix(cosin_df %>% column_to_rownames('Signature'))
  
  assignment <- solve_LSAP(1 - mat)
  
  best <- mat[cbind(seq_len(nrow(mat)), assignment)]
  
  second <- map_dbl(seq_len(nrow(mat)), function(i){
    sort(mat[i, ], decreasing = TRUE)[2]
  })
  
  tibble(
    Signature  = rownames(mat),
    Matched_sig = colnames(mat)[assignment],
    cosine    = best,
    Second    = second,
    Margin    = best - second
  )
}
cosin_best <- map_df( cosin_df, match_hung,   .id = "Bootstrap")

write_tsv(cosin_best, '1_Signature/Bootstrap/SBS96_K13.HungarianMatching.cosine.tsv')


# Heatmap as an example ===========
bs = 22
order_bs = cosin_best %>% filter(Bootstrap == paste0('Bootstrap_',bs)) %>% arrange(as.integer(str_extract(Matched_sig, "\\d+"))) %>% pull(Signature)
bs_mat = as.matrix(cosin_df[[bs]] %>% column_to_rownames('Signature'))[order_bs, ]

pdf(paste0('1_Signature/Bootstrap/Heatmap.Bootstrap_', bs, '.pdf'), w = 6, h = 5)
pheatmap(t(bs_mat), cluster_rows = F, cluster_cols = F,  main = paste('Bootstrap', bs),name = 'Cosine similarity' )
dev.off()

# Boxplot using 100 bootstraps ========
pb_cos = ggbarplot(cosin_best, x = 'Matched_sig',xlab = 'Signature',y = 'cosine',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.95, lty = 2 , color = 'blue') + 
  geom_hline(yintercept = 0.9, lty = 2 , color = 'red') 

topptx(pb_cos,filename = plot_file, w = 5, h = 3 ,append = T , title = 'Signature reproducibility (Hungarian matching)')

# recovery rate ==========
cutoff_cos = 0.95
cosin_best.ratio = cosin_best %>% group_by(Matched_sig) %>% 
  summarise(n_best = n(), n_recovery = sum(cosine >= cutoff_cos))

pb_rr = ggbarplot(cosin_best.ratio, x = 'Matched_sig', xlab = 'Signature',y = 'n_recovery', 
                  order = str_sort(cosin_best.ratio$Matched_sig, numeric = T), 
                  ylab = 'Recovery rate (%)', label = T)

topptx(pb_rr,filename = plot_file, w = 5, h = 3 ,append = T , title = 'Signature recovery rate (Hungarian matching)')


# =============== Step4: Evalutaion - Sample Exposure: Bootstrap sigs vs Original sigs ==============

# read bootstrap exposure ----
sbs_og.exp = read_tsv('0.data/Sample_information.xls')  %>% select(Sample, `Sig S1`:`Sig S13`)

exp_files <- list.files(pattern = "\\.SBS96_S13_NMF_Activities.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK//' )

sbs_bs.exp <- exp_files %>%
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(Sample = Samples) )

num2pct <- function(df.exp){
  df.exp %>% gather(Signature, n_mut, - Sample) %>% 
    group_by(Sample) %>% mutate(sum_mut = sum(n_mut)) %>% ungroup() %>% 
    group_by(Sample, Signature) %>% summarise(pct_mut = n_mut/sum_mut* 100) %>% 
    spread(Signature, pct_mut) %>% 
    arrange(Sample) %>% column_to_rownames('Sample') %>% as.matrix()
}

sbs_og.exp.pct = num2pct(sbs_og.exp)
sbs_bs.exp.pct = map(sbs_bs.exp, num2pct)


cosin_best = read_tsv('1_Signature/Bootstrap/SBS96_K13.HungarianMatching.cosine.tsv')

# cal_cor <- function(Bootstrap, origin_sig, matched_sig){
#   
#   cor(sbs_og.exp.pct[,matched_sig],exp_files[[Bootstrap]][,matched_sig] ) # need Sample matching
#   
# }

# Pearson correlation
cal_cor <- function(Bootstrap, Signature, Matched_sig, og = sbs_og.exp.pct, boot = sbs_bs.exp.pct) {
  common <- intersect(rownames(og), rownames(boot[[Bootstrap]]))
  a <- og[common,Matched_sig]
  b <- boot[[Bootstrap]][common, Signature]
  ct <- suppressWarnings(cor.test(a, b, method = "pearson"))
  tibble::tibble(
    Bootstrap = Bootstrap,
    Signature = Signature,
    Matched_sig = Matched_sig,
    r = unname(ct$estimate),
    pvalue = ct$p.value,
    mean_exposure_diff = mean(b - a, na.rm = TRUE)
  )
}


cor_res <- cosin_best %>% transmute(Bootstrap, Signature, Matched_sig) %>% pmap_dfr(cal_cor)
sum(cor_res$pvalue>0.05)
write_tsv(cor_res, '1_Signature/Bootstrap/PearsonCorrelation.Signatures.xls') 

ps_pr = ggstripchart(cor_res , x = 'Matched_sig', y = 'r',  add = 'boxplot', size = 0.5,
                   xlab = 'Signature',  ylab = 'Person correlation', outlier.shape = NA)

pb_pr = ggboxplot(cor_res , x = 'Matched_sig', y = 'r', xlab = 'Signature', ylab = 'Person correlation', outlier.shape = NA)


pb_cos = ggbarplot(cor_res, x = 'Matched_sig', y = 'r', xlab = 'Signature',  ylab = 'Person correlation',add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.9, lty = 2 , color = 'red') 


topptx(ps_pr,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')
topptx(pb_pr,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')
topptx(pb_cos,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')


# plot correlation
plot_cor <- function(Bootstrap, Signature, Matched_sig, og = sbs_og.exp.pct, boot = sbs_bs.exp.pct) {
  common <- intersect(rownames(og), rownames(boot[[Bootstrap]]))
  a <- og[common, Matched_sig ]
  b <- boot[[Bootstrap]][common, Signature]
  
  df = as.data.frame( cbind(a,b)  )
  colnames(df) = c('orig', 'boot')
  
  ggscatter( df, x = 'orig', y = 'boot',   
             add = "reg.line",  conf.int = FALSE, add.params = list(color = "blue", size = 0.7),
             cor.coef = TRUE,   cor.method = "pearson", 
             cor.coeff.args = list(label.x.npc = "left", label.y.npc = "top", color = "blue"),
             xlab = paste0("Original (", Matched_sig , ")"),
             ylab = paste0(Bootstrap, " (", Signature, ")")
  ) 
}

bs.sig9 = cosin_best %>% filter(Bootstrap == 'Bootstrap_22', grepl('S9', Matched_sig)) %>% pull(Signature)
ps_cor = plot_cor('Bootstrap_22', bs.sig9, 'Sig S9' )
topptx(ps_cor,filename = plot_file, w = 4, h = 4 ,append = T , title = 'Pearson correlation ')


#=============== DBS & Indel =================

#------- DBS ----------

# 1. DBS-Cosine
dbs_og = read_tsv('_Ref/ourDBS.tsv') 
dbs_bs <- list.files(pattern = "\\.DBS78_S4_Signatures.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK//' ) %>% 
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(MutationsType = MutationType))
cosin_dbs<- map(dbs_bs, ~ mycosin_dbs(.x, dbs_og))

cosin_best_dbs <- map_df( cosin_dbs, match_hung,   .id = "Bootstrap")
write_tsv(cosin_best_dbs, '1_Signature/Bootstrap/DBS78_K4.HungarianMatching.cosine.tsv')

pb_cos = ggbarplot(cosin_best_dbs, x = 'Matched_sig', xlab = 'Signature', y = 'cosine',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.95, lty = 2 , color = 'red') 

topptx(pb_cos,filename = plot_file, w = 5, h = 3 ,append = T , title = 'DBS Signature reproducibility (Hungarian matching)')

cutoff_cos = 0.95
cosin_best.ratio.dbs = cosin_best_dbs %>% group_by(Matched_sig) %>% summarise(n_best = n(), n_recovery = sum(cosine >= cutoff_cos))
pb_rr = ggbarplot(cosin_best.ratio.dbs, x = 'Matched_sig', xlab = 'Signature',y = 'n_recovery', 
                  order = str_sort(cosin_best.ratio.dbs$Matched_sig, numeric = T), 
                  ylab = 'Recovery rate (%)', label = T)

topptx(pb_rr,filename = plot_file, w = 5, h = 3 ,append = T , title = 'Signature recovery rate (Hungarian matching)')


# 2. Exposure correlation
dbs_og.exp = read_tsv('0.data/Sample_information.xls')  %>% select(Sample, `Sig D1`:`Sig D4`)

dbs_bs.exp <- list.files(pattern = "\\.DBS78_S4_NMF_Activities.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK//' ) %>% 
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(Sample = Samples))
dbs_og.exp.pct = num2pct(dbs_og.exp)
dbs_bs.exp.pct = map(dbs_bs.exp, num2pct)

cor_res.dbs <- cosin_best_dbs %>% transmute(Bootstrap, Signature , Matched_sig) %>% 
  pmap_dfr(cal_cor, og = dbs_og.exp.pct, boot=  dbs_bs.exp.pct)
write_tsv(cor_res.dbs, '1_Signature/Bootstrap/PearsonCorrelation.DBS.Signatures.xls') 

pb_cos = ggbarplot(cor_res.dbs, x = 'Matched_sig', y = 'r', xlab = 'Signature',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.9, lty = 2 , color = 'red') 
topptx(pb_cos,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')


#------- ID ----------

# 1. ID-Cosine
id_og = read_tsv('_Ref/ourIDS.tsv') 
id_bs <- list.files(pattern = "\\.ID83_S3_Signatures.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK//' ) %>% 
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(MutationsType = MutationType))
cosin_id<- map(id_bs, ~ mycosin_id(.x, id_og))

cosin_best_id <- map_df( cosin_id, match_hung,   .id = "Bootstrap")
write_tsv(cosin_best_id, '1_Signature/Bootstrap/ID83_K3.HungarianMatching.cosine.tsv')

pb_cos = ggbarplot(cosin_best_id,x = 'Matched_sig', xlab = 'Signature', y = 'cosine',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.95, lty = 2 , color = 'red') 

topptx(pb_cos,filename = plot_file, w = 5, h = 3 ,append = T , title = 'ID Signature reproducibility (Hungarian matching)')

cutoff_cos = 0.95
cosin_best.ratio.id = cosin_best_id %>% group_by(Matched_sig ) %>% summarise(n_best = n(), n_recovery = sum(cosine >= cutoff_cos))
pb_rr = ggbarplot(cosin_best.ratio.id, x = 'Matched_sig', xlab = 'Signature', y = 'n_recovery', 
                  order = str_sort(cosin_best.ratio.id$Matched_sig, numeric = T), 
                  ylab = 'Recovery rate (%)', label = T)

topptx(pb_rr,filename = plot_file, w = 5, h = 3 ,append = T , title = 'Signature recovery rate (Hungarian matching)')

# 2. Exposure correlation
id_og.exp = read_tsv('0.data/Sample_information.xls')  %>% select(Sample, `Sig ID1`:`Sig ID3`)
id_bs.exp <- list.files(pattern = "\\.ID83_S3_NMF_Activities.txt", full.names = TRUE, path = '1_Signature/Bootstrap/Signature_sameK/' ) %>% 
  set_names(paste0("Bootstrap_", 1:100)) %>%
  map(~ read_tsv(.x, show_col_types = FALSE) %>% rename(Sample = Samples))
id_og.exp.pct = num2pct(id_og.exp)
id_bs.exp.pct = map(id_bs.exp, num2pct)


cor_res.id<- cosin_best_id %>% transmute(Bootstrap, Signature , Matched_sig) %>% 
  pmap_dfr(cal_cor, og = id_og.exp.pct   , boot= id_bs.exp.pct )
write_tsv(cor_res.id, '1_Signature/Bootstrap/PearsonCorrelation.ID.Signatures.xls') 

pb_cos = ggbarplot(cor_res.id, x = 'Matched_sig', y = 'r', xlab = 'Signature',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.9, lty = 2 , color = 'red') 
topptx(pb_cos,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')



# plot together (DBS+ID) ------
pb_cos = ggbarplot(bind_rows(cosin_best_dbs, cosin_best_id), x = 'Matched_sig', xlab = 'Signature', y = 'cosine',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.95, lty = 2 , color = 'red') 

topptx(pb_cos,filename = plot_file, w = 5, h = 3 ,append = T , title = 'DBS+ID Signature reproducibility (Hungarian matching)')

cutoff_cos = 0.95
pb_rr = ggbarplot(bind_rows(cosin_best.ratio.dbs, cosin_best.ratio.id), x = 'Matched_sig', xlab = 'Signature',y = 'n_recovery', 
                  ylab = 'Recovery rate (%)', label = T)

topptx(pb_rr,filename = plot_file, w = 5, h = 3 ,append = T , title = 'Signature recovery rate (Hungarian matching)')

pb_cos = ggbarplot(bind_rows(cor_res.dbs, cor_res.id), x = 'Matched_sig', xlab = 'Signature',y = 'r',  add = c("mean_sd"),  error.plot = "errorbar", ylim = c(0,1)) + 
  geom_hline(yintercept = 0.9, lty = 2 , color = 'red') 
topptx(pb_cos,filename = plot_file, w = 6, h = 3 ,append = T , title = 'Pearson correlation ')




