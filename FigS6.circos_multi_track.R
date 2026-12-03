# =============================================================================
# Circos：Sample_information 
# From inner to outer：
#   1) Subtype 
#   2) BER–NHEJ  strip
#   3) Kataegis  (APOBEC/K1/K2)
#   4) ID1–ID2 exposure 
#   5) D1–D4 exposure 
#   6) S1–S16 exposure 
#   7) N_kataegis 
#   8) SBS/DINUC/INDEL 
#   9) Subtype  label
# =============================================================================

library(tidyverse)
library(circlize)
library(paletteer)
library(RColorBrewer)



# 与 4_Plot_Statistic.Rmd 一致
order_subtype <- c(
  "U-CLL", "M-CLL", "cMCL", "nnMCL",
  "BL", "FL", "GCB-DLBCL", "ABC-DLBCL",
  "MM", "U-DLBCL", "un-DLBCL", "un-BNHL"
)

# ---------- 数据读入与排序 ----------------------------------------------------
df <- read_tsv(
  "0.data/Sample_information.xls",
  na = c("", "NA"),
  show_col_types = FALSE
) %>%
  mutate(
    SBS   = replace_na(SBS, 0L),
    DINUC = replace_na(DINUC, 0L),
    INDEL = replace_na(INDEL, 0L),
    N_kataegis = replace_na(N_kataegis, 0L)
  ) %>%
  arrange(factor(Subtype, levels = order_subtype), desc(SBS))

df <- df %>%
  filter(Subtype %in% order_subtype) %>%
  group_by(Subtype) %>%
  mutate(
    sector = factor(Subtype, levels = order_subtype),
    x      = row_number() - 1L
  ) %>%
  ungroup()

# 各类 signature 列
s_cols  <- paste0("Sig S", 1:13)
d_cols  <- paste0("Sig D", 1:4)
id_cols <- paste0("Sig ID", 1:3)

df <- df %>%
  mutate(
    s_sum  = rowSums(select(., all_of(s_cols)),  na.rm = TRUE),
    d_sum  = rowSums(select(., all_of(d_cols)),  na.rm = TRUE),
    id_sum = rowSums(select(., all_of(id_cols)), na.rm = TRUE)
  )

for (c in s_cols)  df[[paste0(c,  "_pct")]] <- ifelse(df$s_sum  > 0, df[[c]]  / df$s_sum,  1/length(s_cols))
for (c in d_cols)  df[[paste0(c,  "_pct")]] <- ifelse(df$d_sum  > 0, df[[c]]  / df$d_sum,  1/length(d_cols))
for (c in id_cols) df[[paste0(c, "_pct")]] <- ifelse(df$id_sum > 0, df[[c]] / df$id_sum, 1/length(id_cols))

# Kataegis 组成百分比
df <- df %>%
  mutate(
    k1 = replace_na(N_kataegis_APOBEC, 0),
    k2 = replace_na(N_kataegis_K1,     0),
    k3 = replace_na(N_kataegis_K2,     0),
    k_sum = k1 + k2 + k3
  ) %>%
  mutate(
    k1_pct = ifelse(k_sum > 0, k1 / k_sum, 1/3),
    k2_pct = ifelse(k_sum > 0, k2 / k_sum, 1/3),
    k3_pct = ifelse(k_sum > 0, k3 / k_sum, 1/3)
  )

# BER ~ NHEJ 注释列
pathway_cols <- c(
  "BER", "CCC", "DDR", "DNA replication",
  "FA", "HR", "MMR", "NER", "NHEJ"
)
pathway_mat <- as.matrix(df[, pathway_cols])
ny <- ncol(pathway_mat)

# color
pal_sbs <- structure(paletteer_d("palettetown::weepinbell"), names = str_c('Sig ', 1:13))
pal_dbs  <- structure(head(paletteer_d("ggthemes::Miller_Stone"),4) , names = str_c('Sig D', 1:4))
pal_id <- structure(head(paletteer_d("ggthemes::wsj_rgby"), 3) , names = str_c('Sig ID', 1:3))

col_kataegis <- c("#00FF00", "#FF0000", "#0000FF")  # APOBEC, K1, K2

col_subtype <- structure(
  brewer.pal(12, "Paired")[c(1:4, 7:8, 5:6, 10, 11, 9, 12)],
  names = order_subtype
)

# 轨道高度（总和 < 1，避免空间不足）
ht_subtype  <- 0.04  # subtype 颜色条（最外）
ht_pathway  <- 0.10  # BER–NHEJ strip
ht_kata     <- 0.08  # Kataegis 组成
ht_stack    <- 0.10  # S/D/ID 堆积（一个轨道宽度）
ht_nkata    <- 0.05  # N_kataegis 柱
ht_number   <- 0.05  # SBS/DINUC/INDEL 柱
ht_label    <- 0.03  # subtype label

# ---------- 数量列截断到 95% 分位（上限=Q0.95，超出的截断到该值） ---------------
q_SBS    <- quantile(df$SBS,        0.95, na.rm = TRUE)
q_DINUC  <- quantile(df$DINUC,      0.95, na.rm = TRUE)
q_INDEL  <- quantile(df$INDEL,      0.95, na.rm = TRUE)
q_NKATA  <- quantile(df$N_kataegis, 0.95, na.rm = TRUE)

df <- df %>%
  mutate(
    SBS_cap    = pmin(SBS,        q_SBS),
    DINUC_cap  = pmin(DINUC,      q_DINUC),
    INDEL_cap  = pmin(INDEL,      q_INDEL),
    NKATA_cap  = pmin(N_kataegis, q_NKATA)
  )


# ---------- 初始化 circos -----------------------------------------------------
# dir.create("Results",        showWarnings = FALSE)
# dir.create("Results/2.Signature_exposure/", showWarnings = FALSE)

pdf("Results/2.Signature_exposure//circos_multi_track.pdf", width = 10, height = 10)

circos.clear()
# 首尾之间整体留约 25% 角度（只在最后一个 subtype 和第一个 subtype 之间留大空白）
n_sectors <- length(order_subtype)
gap_after <- c(rep(2, n_sectors - 1), 360 * 0.025)

circos.par(
  start.degree  = 180,
  # gap.after     = gap_after,
  track.margin  = c(0.002, 0.002),
  cell.padding  = c(0, 0, 0, 0)
)

# 关键：sector 顺序已由 df$sector (factor) 确定；扇形宽度按各 subtype 的 sample 数
# xlim 两端各留 0.5，避免 circos.rect(x ± 0.4) 在每个 sector 首/末样本处越界被裁剪
sector_xlim <- df %>%
  group_by(sector) %>%
  summarise(xmin = min(x) - 0.5, xmax = max(x) + 0.5, .groups = "drop")
sector_xlim <- sector_xlim[match(order_subtype, sector_xlim$sector), ]

circos.initialize(
  factors = df$sector,
  x       = df$x,
  xlim    = as.matrix(sector_xlim[, c("xmin", "xmax")])
)

# ---------- 1. Subtype  ---------------------------------------
circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_label * 2,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    xlim <- get.cell.meta.data("xlim")
    sub_col <- col_subtype[as.character(sector.index)]
    # 颜色条（整高）
    circos.rect(
      xlim[1], 0,
      xlim[2], 1,
      sector.index = sector.index,
      col = sub_col, border = NA
    )
    # 环形文字放在颜色条中上部
    circos.text(
      x = mean(xlim),
      y = 0.5,
      labels = sector.index,
      font = 2,
      sector.index = sector.index,
      facing = "outside",
      niceFacing = TRUE,
      cex = 0.65
    )
  }
)



# ---------- 2. BER–NHEJ annotation strip -------------------------------------------
circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_pathway,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    idx <- which(df$sector == sector.index)
    for (j in idx) {
      for (k in seq_len(ny)) {
        y0 <- (k - 1) / ny
        y1 <- k / ny
        fill <- ifelse(is.na(pathway_mat[j, k]), "white", "red")
        circos.rect(
          df$x[j] - 0.4, y0,
          df$x[j] + 0.4, y1,
          sector.index = sector.index,
          col = fill, border = "white", lwd = 0.3
        )
      }
    }
  }
)


# ---------- 3. SBS barplot ----
circos.track(
  factors = df$sector,
  x       = df$x,
  y       = df$SBS_cap,
  ylim    = c(0, q_SBS),
  track.height = ht_number,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    for (i in seq_along(x)) {
      circos.rect(
        x[i] - 0.4, 0,
        x[i] + 0.4, y[i],
        sector.index = sector.index,
        col = "gray20", border = NA
      )
    }
  }
)


# ---------- 3. SBS 100% barplot --------------------------------------------

circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_stack * 1.2,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    idx <- which(df$sector == sector.index)
    for (j in idx) {
      y0 <- 0
      for (k in seq_along(s_cols)) {
        pct <- df[[paste0(s_cols[k], "_pct")]][j]
        # 用 pmin 截断，避免浮点累加误差把最后一段的顶端推到略大于 1
        y1 <- min(y0 + pct, 1)
        circos.rect(
          df$x[j] - 0.4, y0,
          df$x[j] + 0.4, y1,
          sector.index = sector.index,
          col = pal_sbs[k], border = NA
        )
        y0 <- y1
      }
    }
  }
)


# ---------- 4. DBS barplot ----
circos.track(
  factors = df$sector,
  x       = df$x,
  y       = df$DINUC_cap,
  ylim    = c(0, q_DINUC),
  track.height = ht_number,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    for (i in seq_along(x)) {
      circos.rect(
        x[i] - 0.4, 0,
        x[i] + 0.4, y[i],
        sector.index = sector.index,
        col = "gray20", border = NA
      )
    }
  }
)


# ---------- 5. DBS barplot % ----------------------------------------------
circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_stack,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    idx <- which(df$sector == sector.index)
    for (j in idx) {
      y0 <- 0
      for (k in seq_along(d_cols)) {
        pct <- df[[paste0(d_cols[k], "_pct")]][j]
        y1 <- min(y0 + pct, 1)
        circos.rect(
          df$x[j] - 0.4, y0,
          df$x[j] + 0.4, y1,
          sector.index = sector.index,
          col = pal_dbs[k], border = NA
        )
        y0 <- y1
      }
    }
  }
)



# ---------- 6. IDNEL 柱状图（传入 y，panel.fun 内用 x,y 画）----
circos.track(
  factors = df$sector,
  x       = df$x,
  y       = df$INDEL_cap,
  ylim    = c(0, q_INDEL),
  track.height = ht_number,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    for (i in seq_along(x)) {
      circos.rect(
        x[i] - 0.4, 0,
        x[i] + 0.4, y[i],
        sector.index = sector.index,
        col = "gray20", border = NA
      )
    }
  }
)


# ---------- 7. ID1–ID2 堆积百分比 --------------------------------------------

circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_stack,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    idx <- which(df$sector == sector.index)
    for (j in idx) {
      y0 <- 0
      for (k in seq_along(id_cols)) {
        pct <- df[[paste0(id_cols[k], "_pct")]][j]
        y1 <- min(y0 + pct, 1)
        circos.rect(
          df$x[j] - 0.4, y0,
          df$x[j] + 0.4, y1,
          sector.index = sector.index,
          col = pal_id[k], border = NA
        )
        y0 <- y1
      }
    }
  }
)

# ---------- 8. N_kataegis 柱状图（传入 y，panel.fun 内用 x,y 画）------------
circos.track(
  factors = df$sector,
  x       = df$x,
  y       = df$NKATA_cap,
  ylim    = c(0, q_NKATA),
  track.height = ht_nkata,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    for (i in seq_along(x)) {
      circos.rect(
        x[i] - 0.4, 0,
        x[i] + 0.4, y[i],
        sector.index = sector.index,
        col = "gray20", border = NA
      )
    }
  }
)


# ---------- 9. Kataegis 组成堆积（APOBEC/K1/K2） ------------------------------
circos.track(
  factors = df$sector,
  x       = df$x,
  ylim    = c(0, 1),
  track.height = ht_kata,
  panel.fun = function(x, y) {
    sector.index <- get.cell.meta.data("sector.index")
    idx <- which(df$sector == sector.index)
    for (j in idx) {
      # 若该样本 N_kataegis = 0，则不画任何组成条（整圈空白）
      if (df$k_sum[j] <= 0) next
      y0 <- 0
      pct_vec <- c(df$k1_pct[j], df$k2_pct[j], df$k3_pct[j])
      for (k in 1:3) {
        y1 <- y0 + pct_vec[k]
        circos.rect(
          df$x[j] - 0.4, y0,
          df$x[j] + 0.4, y1,
          sector.index = sector.index,
          col = col_kataegis[k], border = NA
        )
        y0 <- y1
      }
    }
  }
)




# 在正中间加文字标注样本数
par(xpd = NA)
# text(0, 0, labels = "1260 WGS", cex = 1.2, font = 2)

circos.clear()
dev.off()
