# [20260414] Goal:Compare AID and POLH sigantures  
setwd('~/OneDrive - Karolinska Institutet/Documents/Project/Kataegis1260_2026/')

# 0. signature data ============
sig_our = read_tsv('_Ref/ourSBS.tsv')  %>% select(MutationsType, `Sig K1`, `Sig K2`, `Sig S4`, `Sig S9`)

sig_JEM = readxl::read_excel('Results/1.SignaturePattern/Clean.JEM.FigS1B.xlsx') %>% 
  mutate(MutationsType = str_c(str_sub(`...1`, 1,1), '[', `...2`, ']', str_sub(`...1`,3,3))) %>% select(-`...1`,-`...2`)  %>% 
  transmute(MutationsType, `2021_JEM_G7` = G7, `2021_JEM_K1` = K1, `2021_JEM_K2` = K2,
            `2001_JMB_POLH`, 
            `2015_NC_CLL_Sig.cAID`, `2015_NC_CLL_Sig.ncAID`,	
            `2017_Cell_POLH_Sig.C4`, `2017_Cell_POLH_Sig.C7`,	
            `2018_NC_DLBCL_Sig.V6`,	
            `2018_NM_DLBCL_Sig.cAID`,	`2018_NM_DLBCL_Sig.AID2`)


sig_UK = read_tsv('_Ref/SignalDB.2022Science.RefSig.txt') %>% 
  transmute(MutationsType = mutationClass, Signal_SBS9 = SBS9, Signal_SBS127 = SBS127) 

sig_COSMIC= read_tsv('_Ref/COSMIC_v3.6_SBS_GRCh37.txt') %>% 
  transmute(MutationsType = Type, COSMIC_SBS9 = SBS9, COSMIC_SBS84 = SBS84, COSMIC_SBS85 = SBS85)

# sig_lymph = read_tsv('_Ref/2022_Nature_human_lymphocyte.signature.txt') %>% 
#   select(MutationsType, `2022_lymphocyte_SBS9`)

sig_motif = readxl::read_excel('Results/1.SignaturePattern/2019.Alkodsi.DLBCL.xlsx') 

sig.AID.POLH = sig_our %>% left_join(sig_JEM) %>% 
  left_join(sig_UK) %>% left_join(sig_COSMIC) %>%
  # left_join(sig_lymph)  %>% 
  left_join(sig_motif)

# 1. cal cosine similarity =============
cos_mat = cosine(sig.AID.POLH %>%  select(-MutationsType) %>% as.matrix() )
write_tsv(as.data.frame(cos_mat) %>% rownames_to_column(), 'Results/1.SignaturePattern/cosinesimilarity.AID_POLH.tsv')

cos_df = cos_mat %>% 
  as.data.frame() %>% 
  select(`Sig K1`, `Sig K2`) %>% 
  rownames_to_column('Signature') %>% 
  filter(!Signature %in% c('Sig K1', 'Sig K2'))
write_tsv(cos_df, 'Results/1.SignaturePattern/cosinesimilarity.K1_K2.tsv')

# Tree 
d = dist(cos_mat[,c('Sig K1', 'Sig K2')])
h = hclust(d, method = "ward.D2")
plot(h)
pdf("Results/1.SignaturePattern/similarity.pdf",5,5)
plot(h)
dev.off()

order.sig = h$labels[h$order]

p <- pheatmap::pheatmap(cos_mat[,c('Sig K1', 'Sig K2')], cluster_rows = F, cluster_cols = F, 
                        display_numbers  = round(cos_mat[,c('Sig K1', 'Sig K2')],2) )
ggsave(p,filename = 'similar.heatmap.pdf', w = 4, h = 7 )

# 2. plot singature ===================
library(ggsci)
col.cosmic = structure(c('#5ABCEBFF', '#050708FF', '#D33C32FF', '#CBCACBFF', '#ABCD72FF', '#E7C9C6FF'),
                       names = c("C>A", "C>G", "C>T", "T>A", "T>C" ,"T>G"))

order.cosmic = df_sig_feat  %>% mutate(MutType6 = str_sub(MutationsType, 3,5 )) %>% arrange(MutType6, MutationsType) %>% pull(MutationsType)

p.sbs.all <- ggbarplot(sig.AID.POLH %>% gather(SBS, value, -MutationsType) %>% 
                         mutate(SBS = factor(SBS, levels = order.sig) )%>% 
                         mutate(MutType6 = str_sub(MutationsType, 3,5 )),
                       x= 'MutationsType', y = 'value', order = order.cosmic, 
                       color = NA, fill = 'MutType6', palette = col.cosmic, 
                       facet.by = 'SBS', 
                       ncol = 1, 
                       # scale = 'free',
                       x.text.angle = 90) + 
  rremove('xlab') +  rremove('x.text') + rremove('x.ticks') +
  # rremove('ylab') + rremove('y.text') + rremove('y.ticks') + 
  rremove('legend') 

ggsave(p.sbs.all, filename = 'Results/1.SignaturePattern/barplot.signature.SBS.pdf', h = 24, w = 4)


# seperate AID and POLH ====

sig.AID = c("Sig K1"   , "2021_JEM_K1" ,"COSMIC_SBS84" , "2018_NM_DLBCL_Sig.cAID", "2017_Cell_POLH_Sig.C7" , 
            "2015_NC_CLL_Sig.cAID", "COSMIC_SBS85" , "2018_NM_DLBCL_Sig.AID2","2015_NC_CLL_Sig.ncAID",
            "2019_SignatureRCH_Clustered","2019_SignatureRCH_Unclustered", "2021_HMRN_aSHMtargets" ) # "2015_NC_CLL_Sig.cAID" mixture?
sig.POLH = c("Sig K2", "Sig S9" ,  "2001_JMB_POLH" , "2021_JEM_K2"  , "2021_JEM_G7", "Signal_SBS127",  "2017_Cell_POLH_Sig.C4", 
             "Sig S4"  ,  "Signal_SBS9" , "COSMIC_SBS9","2018_NC_DLBCL_Sig.V6",
             "2019_SignatureTW_Clustered"   , "2019_SignatureTW_Unclustered")

# AID -----
m.AID =  cosine(sig.AID.POLH %>%  select(MutationsType,`Sig K2`, one_of(sig.AID) )%>% select(-MutationsType) %>% as.matrix() )
h.AID = hclust(dist(m.AID[-1, c('Sig K1', 'Sig K2')]), method = "ward.D2")
plot(h.AID)
pdf("Results/1.SignaturePattern/AID.similarity_mutPattern.pdf",5,5)
plot(h.AID)
dev.off()
order.AID = h.AID$labels[h.AID$order]

pheatmap::pheatmap(m.AID[-1,c('Sig K1', 'Sig K2')], 
                   cluster_rows = F, cluster_cols = F, 
                   display_numbers  = round(m.AID[-1,c('Sig K1', 'Sig K2')],2),
                   filename = 'Results/1.SignaturePattern/AID.similarity.heatmap.pdf', w = 4, h = 7
)

p.AID <- ggbarplot(sig.AID.POLH %>% gather(SBS, value, -MutationsType) %>% 
                     mutate(SBS = factor(SBS, levels = order.AID) )%>% 
                     filter(SBS %in% sig.AID) %>% 
                     mutate(MutType6 = str_sub(MutationsType, 3,5 )),
                   x= 'MutationsType', y = 'value', order = order.cosmic, 
                   color = NA, fill = 'MutType6', palette = col.cosmic, 
                   facet.by = 'SBS', 
                   ncol = 1, 
                   # scale = 'free',
                   x.text.angle = 90) + 
  rremove('xlab') +  rremove('x.text') + rremove('x.ticks') +
  # rremove('ylab') + rremove('y.text') + rremove('y.ticks') + 
  rremove('legend') 

ggsave(p.AID, filename = 'Results/1.SignaturePattern/AID.signatures.pdf', h = length(sig.AID) , w = 4)
ggsave(p.AID + ylim(0,0.2), filename = 'Results/1.SignaturePattern/AID.signatures.ylim02.pdf', h = length(sig.AID) , w = 4)
ggsave(p.AID + ylim(0,0.15), filename = 'Results/1.SignaturePattern/AID.signatures.ylim015.pdf', h = length(sig.AID) , w = 4)
ggsave(p.AID + ylim(0,0.8), filename = 'Results/1.SignaturePattern/AID.signatures.ylim08.pdf', h = length(sig.AID) , w = 4)

# POLH -----
m.POLH =  cosine(sig.AID.POLH %>%  select(MutationsType,`Sig K1`, one_of(sig.POLH) )%>% select(-MutationsType) %>% as.matrix() )
h.POLH = hclust(dist(m.POLH[-1, c('Sig K1', 'Sig K2')]), method = "ward.D2")
plot(h.POLH)
pdf("Results/1.SignaturePattern/POLH.similarity.pdf",5,5)
plot(h.POLH)
dev.off()

order.POLH = h.POLH$labels[h.POLH$order] %>% rev()

p <- pheatmap::pheatmap(m.POLH[order.POLH,c('Sig K1', 'Sig K2')], 
                        cluster_rows = F, cluster_cols = F,
                        # clustering_method  = 'ward.D2',
                        display_numbers  = round(m.POLH[order.POLH,c('Sig K1', 'Sig K2')],2),
                        filename = 'Results/1.SignaturePattern/POLH.similarity.heatmap.pdf', w = 4, h = 7
)

# order.POLH = rev( rownames(m.POLH[-1,c('Sig K1', 'Sig K2')])[p$tree_row$order]) 

p.POLH <- ggbarplot(sig.AID.POLH %>% gather(SBS, value, -MutationsType) %>% 
                      mutate(SBS = factor(SBS, levels = order.POLH)) %>% 
                      filter(SBS %in% sig.POLH) %>% 
                      mutate(MutType6 = str_sub(MutationsType, 3,5 )),
                    x= 'MutationsType', y = 'value', order = order.cosmic, 
                    color = NA, fill = 'MutType6', palette = col.cosmic, 
                    facet.by = 'SBS', 
                    ncol = 1, 
                    # scale = 'free',
                    x.text.angle = 90) + 
  rremove('xlab') +  rremove('x.text') + rremove('x.ticks') +
  # rremove('ylab') + rremove('y.text') + rremove('y.ticks') + 
  rremove('legend') 

ggsave(p.POLH, filename = 'Results/1.SignaturePattern/POLH.signatures.pdf', h = length(sig.POLH) , w = 4)
ggsave(p.POLH +   ylim(0,0.15) , filename = 'Results/1.SignaturePattern/POLH.signatures.ylim015.pdf', h = length(sig.POLH) , w = 4)
ggsave(p.POLH +   ylim(0,0.1) , filename = 'Results/1.SignaturePattern/POLH.signatures.ylim01.pdf', h = length(sig.POLH) , w = 4)

