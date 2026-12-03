library(tidyverse)
library(cowplot)
library(ggpubr)
library(eoffice)
library(coop)
library(rstatix)
library(RColorBrewer)
library(ggsci)
library(splitstackshape)
library(ComplexHeatmap)
library(paletteer)
library(SigProfilerAssignmentR)
library(SigProfilerPlottingR)
library(ggh4x)

# global variants ----------
order_disease = c('CLL', 'MCL','BL', 'FL', 'DLBCL', 'MM', 'un-BNHL' )
order_subtype = c('U-CLL', 'M-CLL', 'cMCL', 'nnMCL', 'BL', 'FL', 'GCB-DLBCL', 'ABC-DLBCL', 'MM','U-DLBCL', 'un-DLBCL', 'un-BNHL')
select_subtype = c('U-CLL', 'M-CLL',  'cMCL', 'nnMCL', 'BL', 'FL',  'GCB-DLBCL' , 'ABC-DLBCL' , 'MM' )

col_disease = structure( brewer.pal(12, 'Paired')[c(2,4,7, 8, 6, 10, 12 )], names = order_disease)
col_subtype = structure( brewer.pal(12, 'Paired')[c(1:4, 7:8, 5:6, 10, 11,9,12)], names = order_subtype)
col_select_subtype = structure( brewer.pal(12, 'Paired')[c(1:4,7:8, 5:6, 10 )],names = select_subtype)
# col_source = structure(pal_jco()(length(unique(phe$Source))), names = unique(phe$Source))

# Signature: color and order 
pal_s13 <- structure(paletteer_d("palettetown::weepinbell"), names = str_c('S', 1:13))
pal_s13['S7'] = 'grey30'
pal_k3 = structure(c ('red','blue', 'green'),   names = c( 'K1', 'K2', 'K_APOBEC'))

col.sbs = c(pal_s13, pal_k3)
names(col.sbs) = str_c('Sig ', names(col.sbs))

pal_d4  <- structure(head(paletteer_d("ggthemes::Miller_Stone"),4) , names = str_c('D', 1:4))
col.dbs = structure(pal_d4, names =  str_c('Sig D', 1:4))

pal_id3 <- structure(head(paletteer_d("ggthemes::wsj_rgby"), 3) , names = str_c('ID', 1:3))
col.id =  structure(pal_id3, names =  str_c('Sig ID', 1:3))

# pal_id4 <- structure(head(paletteer_d("ggthemes::wsj_rgby"), 4) , names = str_c('ID', 1:4))
# col.id =  structure(pal_id4, names =  str_c('Sig ID', 1:4))
# pal_s13 <- structure(c(), names = str_c('S', 1:13))
# pal_s16 <- structure(paletteer_d("dichromat::GreentoMagenta_16"), names = str_c('S', 1:16))


mycosin <- function(df_feature, ref) {
  cosine(ref %>% left_join(df_feature, by = 'MutationsType') %>% 
           select(-MutationsType) %>% as.matrix()   )  %>%  
    as.data.frame() %>% 
    select(starts_with('Sig')) %>% 
    rownames_to_column('Signature') %>% 
    filter(!grepl('^Sig', Signature ))
}


mycosin_dbs <- function(df_feature, ref) {
  cosine(ref %>% left_join(df_feature, by = 'MutationsType') %>% 
           select(-MutationsType) %>% as.matrix()   )  %>%  
    as.data.frame() %>% 
    select(starts_with('Sig')) %>% 
    rownames_to_column('Signature') %>% 
    filter(!grepl('^Sig', Signature ))
}


mycosin_id <- function(df_feature, ref) {
  cosine(ref %>% left_join(df_feature, by = 'MutationsType') %>% 
           select(-MutationsType) %>% as.matrix()   )  %>%  
    as.data.frame() %>% 
    select(starts_with('Sig')) %>% 
    rownames_to_column('Signature') %>% 
    filter(!grepl('^Sig', Signature ))
}



# convert absolut matrix to pct matrix  -------
num2pct <- function(df.exp){
  df.exp %>% gather(Signature, n_mut, - Sample) %>% 
    group_by(Sample) %>% mutate(sum_mut = sum(n_mut)) %>% ungroup() %>% 
    group_by(Sample, Signature) %>% summarise(pct_mut = n_mut/sum_mut* 100) %>% 
    spread(Signature, pct_mut) %>% 
    arrange(Sample) %>% column_to_rownames('Sample') %>% as.matrix()
}

#sbs_og.exp = read_tsv('0.data/Sample_information.xls')  %>% select(Sample, S1:S16)
# sbs_og.exp.pct = num2pct(sbs_og.exp)


# Hungarian mathcing ---------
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

# cosin_best <- map_df( cosin_df, match_hung,   .id = "Bootstrap")# 
# write_tsv(cosin_best, '1_Signature/Bootstrap/SBS96_K16.HungarianMatching.cosine.tsv')


# Pearson correlation --------- 
cal_cor <- function(Bootstrap, Signature, Matched_sig, og = sbs_og.exp.pct, boot = sbs_bs.exp.pct) {
  common <- intersect(rownames(og), rownames(boot[[Bootstrap]]))
  a <- og[common,Signature]
  b <- boot[[Bootstrap]][common, Matched_sig]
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
#cor_res <- cosin_best %>% transmute(Bootstrap, Signature = str_remove(Signature, 'Sig '), Matched_sig) %>% pmap_dfr(cal_cor)

cal_cor2 <- function(Signature, Matched_sig, og = sbs_og.exp.pct, new = sbs_bs.exp.pct) {
  common <- intersect(rownames(og), rownames(new))
  a <- og[common,Signature]
  b <- new[common, Matched_sig]
  ct <- suppressWarnings(cor.test(a, b, method = "pearson"))
  tibble::tibble(
    Signature = Signature,
    Matched_sig = Matched_sig,
    r = unname(ct$estimate),
    pvalue = ct$p.value,
    mean_exposure_diff = mean(b - a, na.rm = TRUE)
  )
}

