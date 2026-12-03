##================== Significant mutated gene plot ==================## 
##Goal: To show the significant mutated gene in lymphoma
## Process: formmating hg19tohg38 ; Run IntOgen; Plot
## 2026/09/01
##================================== 

setwd('/Users/hui.wan/Library/CloudStorage/OneDrive-KarolinskaInstitutet/Documents/Project/Kataegis1260_2026/')
source('_Script/Functions_for_mutsig.R')
phe = read_tsv('0.data/Sample_information.xls')
disease_sumary = phe %>% select(Sample, Disease, Donor) %>% group_by(Disease ) %>% summarise(N_sample =  n_distinct(Sample), N_donor = n_distinct(Donor))
order_disease = c("CLL" ,   "MCL"  ,   "BL"  ,    "FL"   ,   "DLBCL" ,  "MM"     )

# 1. formating : hg192hg38.R
# 2. Run IntOgen in Dardel by Mingyu: /cfs/klemming/projects/supr/pha2020/private/mingyuyang/forHui/driver/*/combination/*.stouffer.out.gz
# IntoGen used in 2025-FL-CellRepMed: Brown test q<0.05; GDI<2000; lymphchip; mRNA expression; and mut_freq>3%
smg.raw =   read_tsv('3_Mutation/drivers/CBIOP_WXS_DLBCL_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "DLBCL") %>% 
  bind_rows(read_tsv('3_Mutation/drivers/CBIOP_WXS_BL_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "BL") ) %>% 
  bind_rows(read_tsv('3_Mutation/drivers/CBIOP_WXS_CLL_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "CLL") )  %>% 
  bind_rows(read_tsv('3_Mutation/drivers/CBIOP_WXS_FL_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "FL") )  %>% 
  bind_rows(read_tsv('3_Mutation/drivers/CBIOP_WXS_MCL_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "MCL") )  %>% 
  bind_rows(read_tsv('3_Mutation/drivers/CBIOP_WXS_MM_BROAD.tsv.stouffer.out.gz') %>% mutate(Disease = "MM") )  

# filter: Brown test q<0.05 and mut_freq>3%
smg.f = smg.raw %>%
  filter(QVALUE_brown < 0.05) %>%  # brown_q<0.05
  left_join(disease_sumary) %>% mutate(mut_freq = SAMPLES/N_donor * 100) %>% filter(mut_freq >= 3)  #Mut_freq>3%
write_tsv(smg.f %>% select(Disease,mut_freq, SYMBOL:QVALUE_mutpanning, PVALUE_brown, QVALUE_brown) %>% arrange(Disease, - mut_freq), 
          '3_Mutation/drivers/SMGs.filter.xls')
table(smg.f$Disease)



# plot - mut_freq
mat.mut_freq = smg.f %>% select(Gene = SYMBOL, mut_freq, Disease) %>% 
  spread(Disease, mut_freq) %>% column_to_rownames('Gene')

gene.order = data.frame(Gene = rownames(mat.mut_freq), N_disease = rowSums(!is.na(mat.mut_freq)), Mut_Freq = rowMeans(mat.mut_freq, na.rm = T) ) %>% 
  left_join(smg.f %>% transmute(Gene = SYMBOL, Disease = factor(Disease, levels = order_disease)) %>% arrange(Disease) %>% 
              group_by(Gene) %>% summarise(First_Disease = Disease[1], Second_Disease = Disease[2], Third_Disease = Disease[3]) ) %>% 
  arrange(-N_disease, First_Disease, Second_Disease, Third_Disease, -Mut_Freq) # order by common disease, then by mut_freq

mat.mut_freq = mat.mut_freq[gene.order$Gene ,order_disease]

pdf('3_Mutation/drivers/heatmap.mut_freq.pdf', h = 20, w = 6 )
pheatmap::pheatmap(mat.mut_freq, cluster_cols = F, cluster_rows = F ) 
dev.off()



#============= plot - mut_freq group =========
n.gene.per.disease <- colSums(!is.na(mat.mut_freq))

n.disease.per.gene <- rowSums(!is.na(mat.mut_freq))
mean.mut.freq <- rowMeans(mat.mut_freq, na.rm = TRUE)

# # continous color
# max.freq <- max(mat.mut_freq, na.rm = TRUE) # 27
# colour.breaks <- c(3, 5, 10, 20, 30)
# color.group = c("#FEE8C8",  "#FC8D59",  "#EF6548", "#D7301F", "#67000D" )
# mut.freq.col <- circlize::colorRamp2( colour.breaks,color.group)


# discrete color
freq.labels <- c( "3–5", "5–10", "10–20", "20–30" )
color.group = c("#FEE8C8",  "#FC8D59",  "#EF6548", "#D7301F", "#67000D" )
mut.freq.col <- circlize::colorRamp2( colour.breaks, color.group)

mat.freq.group <- matrix(
  as.character(cut(
    as.vector(as.matrix(mat.mut_freq)),
    breaks = c( 3, 5, 10, 20, 30),
    labels = freq.labels, # discreate
    right = FALSE                    # 例如 3 属于 3–5；5 属于 5–10
  )),
  nrow = nrow(mat.mut_freq),
  ncol = ncol(mat.mut_freq),
  dimnames = dimnames(mat.mut_freq)
)

freq.color = structure(color.group, names = freq.labels)

# top bar 
top.anno <- HeatmapAnnotation(
  `No. SMGs` = anno_barplot(
    n.gene.per.disease,
    gp = gpar(fill = "grey50", col = NA),
    add_numbers = T, numbers_rot = 0,
    border = FALSE,
    height = unit(2.2, "cm")
  ),
  annotation_name_side = "left"
)

# right bar
right.anno <- rowAnnotation(
  `No. diseases` = anno_barplot(
    n.disease.per.gene,
    gp = gpar(fill = "grey50", col = NA),
    add_numbers = T,
    border = FALSE,
    width = unit(2.0, "cm"),
    axis_param = list(side = "top", labels_rot = 90 )
  ), 
  annotation_name_side = "top"
)

# heatmap
ht <- Heatmap(
  # mat.mut_freq,  name = "mut_freq",   col = mut.freq.col, # countious color bar
  mat.freq.group,  name = "mut_freq",   col = freq.color, # discreate color square
  na_col = "#F2F2F2",
  top_annotation = top.anno,
  right_annotation = right.anno,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 8),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8),
  column_title = "Disease",
  row_title = "Significant mutated genes", 
   # heatmap_legend_param = list( at = c(3, 5, 10, 20, 30),   labels = c("3", "5", "10", "20", "30")  )  # countious color bar
  heatmap_legend_param = list(  at = names(freq.color), labels = names(freq.color)  )  # discrete color square
)

# # save continous
# pdf("3_Mutation/drivers/heatmap.mut_freq.continus.pdf", height = 20, width = 8 )
# draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
# dev.off()

# save discreted
pdf("3_Mutation/drivers/heatmap.mut_freq.group2.pdf", height = 20, width = 8 )
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()





