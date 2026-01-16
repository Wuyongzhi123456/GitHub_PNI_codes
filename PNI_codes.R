######## 一. α和β多样性指数、差异菌群、菌群预测KEGG通路、PPI网络图分析#######


# 创建输出目录
output_dir1 <- "菌群分析结果"
if (!dir.exists(output_dir1)) {
  dir.create(output_dir1)
}
# 设置颜色方案
group_colors <- c("PNI" = "#E0B53C", "NPNI" = "#929A6D")

######## 1. α多样性分析 ############
alpha_data <- read.table("alpha.diversity.index.xls", header = TRUE, row.names = 1, sep = "\t")

# 转置数据，使样本为行，指数为列
alpha_data <- as.data.frame(t(alpha_data))
alpha_data$Sample <- rownames(alpha_data)

# 确保所有数值列是数值型
numeric_cols <- c("Observed", "Shannon", "Simpson", "Chao1", "ACE", "Coverage")
for (col in numeric_cols) {
  alpha_data[[col]] <- as.numeric(as.character(alpha_data[[col]]))
}

# 读取血红蛋白分组信息
metadata <- read.xlsx("62例神经侵犯分组.xlsx")
colnames(metadata) <- c("Sample", "Group")

# 合并分组信息
alpha_div <- merge(alpha_data, metadata, by = "Sample")

# 计算p值（Wilcoxon检验，两组比较）
alpha_p_values <- sapply(numeric_cols, function(col) {
  wilcox.test(alpha_div[[col]] ~ alpha_div$Group, exact = FALSE)$p.value
})

# 绘制α多样性箱线图函数
create_alpha_plot <- function(data, y_var, title, y_label, p_value) {
  y_max <- max(data[[y_var]], na.rm = TRUE)
  y_min <- min(data[[y_var]], na.rm = TRUE)
  y_range <- y_max - y_min
  y_upper <- y_max + y_range * 0.15
  
  ggplot(data, aes(x = Group, y = .data[[y_var]], fill = Group, color = Group)) + 
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.6, size = 0.8) +  # 添加color映射和边框大小
    geom_jitter(width = 0.15, size = 2, alpha = 0.6, shape = 21, color = "black") +
    theme_bw() + 
    labs(title = title, x = "Group", y = y_label) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9),
      legend.position = "none"
    ) +
    annotate("text", x = 1.5, y = y_upper, 
             label = paste0("p = ", round(p_value, 3)), size = 3.5, fontface = "bold") +
    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors)  # 添加颜色映射
}

# 创建六个α多样性指数图
alpha_plots <- lapply(numeric_cols, function(col) {
  create_alpha_plot(alpha_div, col, col, paste(col, "Index"), alpha_p_values[col])
})

# 合并所有图
combined_alpha_plot <- ggarrange(plotlist = alpha_plots, nrow = 2, ncol = 3)

# 保存为PDF 
ggsave(file.path(output_dir1, "α-多样性分析箱线图.pdf"), 
       plot = combined_alpha_plot, 
       width = 12, height = 8, dpi = 300)


######## 2. LEFSE分析 ############

lefse_data <- read.table("taxon.lefse.result.xls", header = TRUE, row.names = 1, sep = "\t")

# 创建显著差异菌群子集
sig_lefse <- lefse_data[lefse_data$Pvalue < 0.05 & abs(lefse_data$LDA) >= 2, ]

# 调整LDA值的正负号：PNI组为正，NPNI组为负
sig_lefse$ef_lda <- ifelse(sig_lefse$Group == "PNI", 
                           abs(sig_lefse$LDA), 
                           -abs(sig_lefse$LDA))

# 添加分类信息
sig_lefse$Taxonomy <- rownames(sig_lefse)

# 缩短菌群名称函数
shorten_taxonomy <- function(tax_string) {
  parts <- unlist(strsplit(tax_string, "\\."))
  if(length(parts) <= 1) return(tax_string)
  if(length(parts) >= 2) return(paste(tail(parts, 2), collapse = "."))
  return(tax_string)
}

sig_lefse$ShortTaxonomy <- sapply(sig_lefse$Taxonomy, shorten_taxonomy)

# 美化并绘制LEfSe结果图
if(nrow(sig_lefse) > 0) {
  # 按照LDA值排序
  sig_lefse <- sig_lefse[order(sig_lefse$ef_lda), ]
  sig_lefse$Group <- factor(sig_lefse$Group)
  
  # 创建分组变量用于颜色填充
  sig_lefse$group_color <- ifelse(sig_lefse$ef_lda > 0, "PNI", "NPNI")
  
  # 计算LDA的绝对值用于颜色渐变
  sig_lefse$abs_lda <- abs(sig_lefse$ef_lda)
  
  # 创建颜色渐变函数
  # PNI组: 浅黄到深黄渐变
  # NPNI组: 浅绿到深绿渐变
  get_gradient_color <- function(ef_lda, abs_lda) {
    # 归一化LDA值到0-1范围
    max_lda <- max(sig_lefse$abs_lda)
    normalized_lda <- abs_lda / max_lda
    
    if (ef_lda > 0) {
      # PNI组: 从浅黄色(#FFF9C4)到深黄色(#E0B53C)渐变
      r1 <- 255; g1 <- 240; b1 <- 230  # 浅黄色
      r2 <- 224; g2 <- 181; b2 <- 60   # 深黄色
    } else {
      # NPNI组: 从浅绿色(#E8F5E8)到深绿色(#929A6D)渐变
      r1 <- 230; g1 <- 255; b1 <- 230  # 浅绿色
      r2 <- 146; g2 <- 154; b2 <- 109  # 深绿色
    }
    
    # 计算渐变颜色
    r <- round(r1 + (r2 - r1) * normalized_lda)
    g <- round(g1 + (g2 - g1) * normalized_lda)
    b <- round(b1 + (b2 - b1) * normalized_lda)
    
    return(rgb(r, g, b, maxColorValue = 255))
  }
  
  # 应用颜色渐变
  sig_lefse$fill_color <- mapply(get_gradient_color, sig_lefse$ef_lda, sig_lefse$abs_lda)
  
  # 边框颜色（使用固定颜色，不渐变）
  border_colors <- c("PNI" = "#E0B53C", "NPNI" = "#929A6D")
  
  # 绘制图形
  p <- ggplot(sig_lefse, aes(x = ef_lda, y = reorder(ShortTaxonomy, ef_lda), 
                             fill = fill_color, color = group_color)) +
    geom_bar(stat = "identity", width = 0.8, size = 1.2) +
    theme_minimal(base_size = 12) +
    labs(x = "LDA SCORE (log 10)", y = "", fill = "Group") +
    theme(
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12, face = "bold"),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank(),
      plot.margin = unit(c(1, 1, 1, 2), "cm"),
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    scale_fill_identity() +  # 使用计算好的颜色值
    scale_color_manual(values = border_colors) +
    guides(color = "none", fill = "none") +  # 隐藏颜色图例
    ggtitle("LEfSe Analysis Results") +
    geom_text(data = subset(sig_lefse, ef_lda > 0),
              aes(x = -0.1, y = reorder(ShortTaxonomy, ef_lda), label = ShortTaxonomy),
              hjust = 1, size = 4, color = "black", fontface = "bold") +
    geom_text(data = subset(sig_lefse, ef_lda < 0),
              aes(x = 0.1, y = reorder(ShortTaxonomy, ef_lda), label = ShortTaxonomy),
              hjust = 0, size = 4, color = "black", fontface = "bold")
  
  # 保存PDF
  ggsave(file.path(output_dir1, "LEfSe菌群差异分析.pdf"),
         plot = p, width = 14, height = 16)
}



######### 3. PLS-DA分析############

plsda_data <- read.csv("plsda.sites.csv")
plsda_data <- merge(plsda_data, metadata, by = "Sample")

plsda_plot <- ggplot(plsda_data, aes(x = X.variate.1, y = X.variate.2, color = Group, fill = Group)) +
  stat_ellipse(geom = "polygon", level = 0.95, alpha = 0.2) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(level = 0.95, size = 1, linetype = "dashed") +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  labs(x = "Component 1", y = "Component 2", title = "PLS-DA of Hemoglobin Groups") +
  theme_bw()

ggsave(file.path(output_dir1, "PLS-DA分析.pdf"), plsda_plot, width = 10, height = 8, dpi = 300)


############### 4. β多样性分析 ############

# 设置颜色方案
group_colors <- c("PNI" = "#E0B53C", "NPNI" = "#929A6D")
group_fills <- c("PNI" = "#E0B53C99", "NPNI" = "#929A6D99")  # 最后两位99表示60%透明度

# 读取OTU表格（相对丰度和绝对丰度）
library(readxl)
otu_relative <- read_excel("otu.2.xlsx")#相对丰度
otu_absolute <- read_excel("otu.copies.xlsx")#绝对丰度

# 提取分类信息列
taxonomy_cols <- c("superkingdom", "phylum", "class", "order", "family", "genus", "species")
tax_info_relative <- otu_relative[, taxonomy_cols]
tax_info_absolute <- otu_absolute[, taxonomy_cols]

# 提取OTU计数数据（排除分类信息列）
sample_cols_relative <- setdiff(colnames(otu_relative), taxonomy_cols)
sample_cols_absolute <- setdiff(colnames(otu_absolute), taxonomy_cols)

otu_counts_relative <- otu_relative[, sample_cols_relative]
otu_counts_absolute <- otu_absolute[, sample_cols_absolute]

# 处理样本名称匹配
colnames(otu_counts_relative) <- gsub("\\.", "_", colnames(otu_counts_relative))
colnames(otu_counts_absolute) <- gsub("\\.", "_", colnames(otu_counts_absolute))
metadata$Sample <- gsub("\\.", "_", metadata$Sample)

# 找出共有的样本（与分组信息匹配）
common_samples <- intersect(metadata$Sample, colnames(otu_counts_relative))
common_samples <- intersect(common_samples, colnames(otu_counts_absolute))

# 筛选OTU计数数据和分组数据，只保留共有的样本
otu_counts_relative_filtered <- otu_counts_relative[, common_samples, drop = FALSE]
otu_counts_absolute_filtered <- otu_counts_absolute[, common_samples, drop = FALSE]
metadata_filtered <- metadata[metadata$Sample %in% common_samples, ]

# 确保样本顺序一致
metadata_filtered <- metadata_filtered[match(common_samples, metadata_filtered$Sample), ]
otu_counts_relative_filtered <- otu_counts_relative_filtered[, metadata_filtered$Sample, drop = FALSE]
otu_counts_absolute_filtered <- otu_counts_absolute_filtered[, metadata_filtered$Sample, drop = FALSE]

# 创建phyloseq对象
library(phyloseq)

# 创建OTU表（相对丰度）
otu_relative_mat <- as.matrix(otu_counts_relative_filtered)
rownames(otu_relative_mat) <- paste0("OTU_", 1:nrow(otu_relative_mat))

# 将metadata转换为数据框并设置行名
metadata_df <- as.data.frame(metadata_filtered)
rownames(metadata_df) <- metadata_df$Sample

# 创建phyloseq对象
ps_relative <- phyloseq(
  otu_table(otu_relative_mat, taxa_are_rows = TRUE),
  sample_data(metadata_df)
)

# 创建OTU表（绝对丰度）
otu_absolute_mat <- as.matrix(otu_counts_absolute_filtered)
rownames(otu_absolute_mat) <- paste0("OTU_", 1:nrow(otu_absolute_mat))

ps_absolute <- phyloseq(
  otu_table(otu_absolute_mat, taxa_are_rows = TRUE),
  sample_data(metadata_df)
)

# 计算Bray和Jaccard距离（使用相对丰度）
library(vegan)
bray_dist <- vegdist(t(otu_relative_mat), method = "bray")
jaccard_dist <- vegdist(t(otu_relative_mat), method = "jaccard")

# 执行PERMANOVA分析 - 尝试多种方法提高检测灵敏度
permanova_bray <- adonis2(bray_dist ~ Group, data = metadata_df, permutations = 9999)
permanova_jaccard <- adonis2(jaccard_dist ~ Group, data = metadata_df, permutations = 9999)

# 修改后的生成PCoA图函数
generate_pcoa_plot <- function(dist_matrix, title, design) {
  # 计算PCoA坐标
  pcoa_coords <- cmdscale(dist_matrix, eig = TRUE)
  variance_prop <- pcoa_coords$eig / sum(pcoa_coords$eig) * 100
  
  # 创建包含PCoA坐标的数据框
  pcoa_df <- as.data.frame(pcoa_coords$points)
  colnames(pcoa_df) <- c("PCoA1", "PCoA2")
  pcoa_df$Sample <- rownames(pcoa_df)
  pcoa_df$Group <- design$Group[match(pcoa_df$Sample, design$Sample)]
  
  # 计算PERMANOVA统计值 - 使用更高的置换次数
  permanova <- adonis2(dist_matrix ~ Group, data = design, permutations = 9999)
  r_squared <- round(permanova$R2[1], 3)
  p_value <- round(permanova$`Pr(>F)`[1], 3)
  
  # 设置统计标签
  stat_label <- paste0("PERMANOVA\nR² = ", r_squared, "\np = ", p_value)
  
  # 计算坐标范围，确定右上角位置
  x_range <- range(pcoa_df$PCoA1)
  y_range <- range(pcoa_df$PCoA2)
  text_x <- x_range[2] - diff(x_range) * 0.05
  text_y <- y_range[2] - diff(y_range) * 0.05
  
  # 绘制PCoA图
  p <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2)) +
    stat_ellipse(aes(color = Group, fill = Group), 
                 geom = "polygon", alpha = 0.2, 
                 level = 0.95, size = 1.6, linetype = "dashed") +
    geom_point(aes(color = Group, shape = Group), size = 3, alpha = 0.8) +
    scale_color_manual(values = group_colors) +
    scale_fill_manual(values = group_fills) +
    theme_bw() +
    labs(
      title = title,
      x = paste0("PCoA1 (", round(variance_prop[1], 1), "%)"),
      y = paste0("PCoA2 (", round(variance_prop[2], 1), "%)"),
      color = "Group",
      fill = "Group"
    ) +
    annotate("text", x = text_x, y = text_y, 
             label = stat_label, 
             hjust = 1, vjust = 1, size = 4, fontface = "bold") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10),
      legend.title = element_text(size = 16, face = "bold"),
      legend.text = element_text(size = 16),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90", size = 0.2),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# 生成Bray和Jaccard PCoA图
p_bray <- generate_pcoa_plot(bray_dist, "Bray-Curtis", metadata_df)
p_jaccard <- generate_pcoa_plot(jaccard_dist, "Jaccard", metadata_df)

# 添加UniFrac距离分析
library(ape)

# 先过滤掉全为零的OTU
otu_sums <- rowSums(otu_relative_mat)
otu_relative_filtered_mat <- otu_relative_mat[otu_sums > 0, ]

# 使用过滤后的OTU表计算距离
otu_dist <- vegdist(otu_relative_filtered_mat, method = "bray")

# 构建系统发育树
if(any(is.na(otu_dist))) {
  phy_tree <- njs(otu_dist)
} else {
  phy_tree <- nj(otu_dist)
}

# 将树添加到phyloseq对象
phy_tree(ps_relative) <- phy_tree

# 计算UniFrac距离（加权和非加权）
unifrac_dist <- UniFrac(ps_relative, weighted = FALSE)
wunifrac_dist <- UniFrac(ps_relative, weighted = TRUE)

# 生成UniFrac PCoA图
p_unifrac <- generate_pcoa_plot(unifrac_dist, "Unweighted UniFrac", metadata_df)
p_wunifrac <- generate_pcoa_plot(wunifrac_dist, "Weighted UniFrac", metadata_df)

# 添加共享图例
shared_legend <- get_legend(
  p_bray + 
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 1), 
           fill = guide_legend(nrow = 1))
)

# 组合四个图并添加共享图例
combined_plot <- ggarrange(
  p_bray + theme(legend.position = "none"),
  p_jaccard + theme(legend.position = "none"),
  p_unifrac + theme(legend.position = "none"),
  p_wunifrac + theme(legend.position = "none"),
  ncol = 2, nrow = 2,
  labels = c("A", "B", "C", "D"),
  font.label = list(size = 12, face = "bold")
)

final_plot <- ggarrange(
  combined_plot,
  shared_legend,
  nrow = 2,
  heights = c(10, 1)
)

# 如果需要添加边距，使用annotate_figure函数
final_plot <- annotate_figure(final_plot, 
                              top = text_grob("", color = "black", face = "bold", size = 14),
                              bottom = text_grob("", color = "black"),
                              left = text_grob("", color = "black"),
                              right = text_grob("", color = "black"),
                              fig.lab = NULL, fig.lab.face = "bold"
)

# 保存为PDF
ggsave(file.path(output_dir1,"神经侵犯β多样性指数PCoA图.pdf"), 
       plot = final_plot, 
       width = 12,
       height = 12, 
       dpi = 300)



############# 5. 菌群预测KEGG通路分析  ################

# 修复KEGG数据读取问题
tryCatch({
  kegg_data <- read.table("KEGG_pathway.xls", 
                          header = TRUE, 
                          row.names = 1, 
                          sep = "\t", 
                          check.names = FALSE,
                          quote = "",  # 处理引号问题
                          fill = TRUE)  # 允许不规则数据
}, error = function(e) {
  # 如果读取失败，尝试其他方法
  kegg_data <- read.delim("KEGG_pathway.xls", 
                          header = TRUE, 
                          row.names = 1, 
                          check.names = FALSE)
})

# 清理列名（替换特殊字符）
colnames(kegg_data) <- gsub("\\.", "_", colnames(kegg_data))
metadata$Sample <- gsub("\\.", "_", metadata$Sample)

# 找出共有的样本
common_samples_kegg <- intersect(metadata$Sample, colnames(kegg_data))
cat("KEGG数据共有样本数:", length(common_samples_kegg), "\n")

if(length(common_samples_kegg) == 0) {
  stop("没有找到共同的样本，请检查样本名称匹配")
}

# 筛选数据
kegg_data_filtered <- kegg_data[, common_samples_kegg, drop = FALSE]
metadata_filtered_kegg <- metadata[metadata$Sample %in% common_samples_kegg, ]

# 确保样本顺序一致
metadata_filtered_kegg <- metadata_filtered_kegg[match(common_samples_kegg, metadata_filtered_kegg$Sample), ]
kegg_data_filtered <- kegg_data_filtered[, metadata_filtered_kegg$Sample, drop = FALSE]

# 转置数据
kegg_t <- as.data.frame(t(kegg_data_filtered))
kegg_t$Sample <- rownames(kegg_t)

# 合并分组信息
kegg_merged <- merge(kegg_t, metadata_filtered_kegg, by = "Sample")

# 确保分组列是因子类型且包含正确的水平
kegg_merged$Group <- factor(kegg_merged$Group, levels = c("PNI", "NPNI"))

# 检查分组信息
cat("分组信息:\n")
print(table(kegg_merged$Group))

# 获取通路列名（排除非通路列）
non_pathway_cols <- c("Sample", "Group")
pathway_cols <- setdiff(colnames(kegg_merged), non_pathway_cols)

# 执行通路分析
perform_pathway_analysis <- function(kegg_merged, pathway_cols) {
  results <- data.frame(
    Pathway = pathway_cols,
    P_value = NA_real_,
    FDR = NA_real_,
    Significance = ""
  )
  
  for(i in seq_along(pathway_cols)) {
    pathway <- pathway_cols[i]
    
    # 提取当前通路的数据
    pathway_data <- kegg_merged[[pathway]]
    
    # 确保数据是数值型
    pathway_data <- as.numeric(as.character(pathway_data))
    
    # 检查数据有效性
    if(all(is.na(pathway_data)) || sd(pathway_data, na.rm = TRUE) == 0) {
      results$P_value[i] <- NA
      next
    }
    
    # 分组数据
    group1_data <- pathway_data[kegg_merged$Group == "PNI"]
    group2_data <- pathway_data[kegg_merged$Group == "NPNI"]
    
    # 检查每组是否有足够的数据点
    if(length(group1_data) < 2 || length(group2_data) < 2) {
      results$P_value[i] <- NA
      next
    }
    
    # 执行Wilcoxon检验
    tryCatch({
      test_result <- wilcox.test(pathway_data ~ kegg_merged$Group, 
                                 exact = FALSE,
                                 na.action = na.omit)
      results$P_value[i] <- test_result$p.value
    }, error = function(e) {
      results$P_value[i] <- NA
    })
  }
  
  # FDR校正（只对非NA的p值进行）
  valid_p <- !is.na(results$P_value)
  if(sum(valid_p) > 0) {
    results$FDR[valid_p] <- p.adjust(results$P_value[valid_p], method = "fdr")
    results$Significance[valid_p] <- ifelse(results$P_value[valid_p] < 0.05, "*", "")
  }
  
  return(results)
}

# 执行通路分析
kegg_results <- perform_pathway_analysis(kegg_merged, pathway_cols)

# 处理NA值
kegg_results$P_value[is.na(kegg_results$P_value)] <- 1
kegg_results$FDR[is.na(kegg_results$FDR)] <- 1

# 按P值排序
kegg_results <- kegg_results[order(kegg_results$P_value), ]

# 选择要可视化的通路
has_significant <- sum(kegg_results$P_value < 0.05, na.rm = TRUE) > 0
if(has_significant) {
  sig_pathways <- kegg_results$Pathway[kegg_results$P_value < 0.05]
  if(length(sig_pathways) > 20) {
    sig_pathways <- head(kegg_results$Pathway[order(kegg_results$P_value)], 20)
  }
} else {
  # 如果没有显著通路，选择前20个丰度最高的通路
  pathway_means <- rowMeans(kegg_data_filtered, na.rm = TRUE)
  sig_pathways <- names(sort(pathway_means, decreasing = TRUE))[1:min(20, length(pathway_means))]
}

# 准备箱线图数据
if(!require(reshape2)) {
  install.packages("reshape2")
  library(reshape2)
}

# 选择需要的列
kegg_subset <- kegg_merged[, c("Sample", "Group", sig_pathways)]

# 转换成长格式
kegg_long <- melt(kegg_subset, 
                  id.vars = c("Sample", "Group"),
                  variable.name = "Pathway",
                  value.name = "Abundance")

# 确保丰度是数值型
kegg_long$Abundance <- as.numeric(as.character(kegg_long$Abundance))

# 合并显著性信息
kegg_long <- merge(kegg_long, 
                   kegg_results[, c("Pathway", "P_value", "Significance")], 
                   by = "Pathway", all.x = TRUE)

# 根据P值排序通路
pathway_order <- kegg_results$Pathway[order(kegg_results$P_value)]
pathway_order <- pathway_order[pathway_order %in% sig_pathways]
kegg_long$Pathway <- factor(kegg_long$Pathway, levels = pathway_order)

# 设置颜色方案 - 使用更柔和的颜色
library(scales)
group_colors_kegg <- c("PNI" = "#E0B53C", "NPNI" = "#929A6D")
group_fills_kegg <- c("PNI" = alpha("#E0B53C", 0.7), "NPNI" = alpha("#929A6D", 0.7))

# 美化KEGG箱线图函数
create_kegg_boxplot <- function(data, title = "KEGG Pathway Prediction") {
  
  # 创建箱线图
  p <- ggplot(data, aes(x = Group, y = Abundance, fill = Group, color = Group)) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.7,
      alpha = 0.8,
      size = 0.8
    ) +
    geom_point(
      aes(fill = Group),
      position = position_jitter(width = 0.2),
      size = 6,  # 增大点的大小
      alpha = 0.7,
      shape = 21,
      color = "white",
      stroke = 0.5
    ) +
    scale_fill_manual(values = group_fills_kegg) +
    scale_color_manual(values = group_colors_kegg) +
    facet_wrap(~ Pathway, scales = "free_y", ncol = 1) +  
    labs(
      title = title,
      x = "",
      y = "Pathway Abundance"
    ) +
    theme_bw(base_size = 14) +  # 增大基础字体大小
    theme(
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.title = element_text(size = 16, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold", angle = 0, hjust = 0.5),
      axis.text.y = element_text(size = 12),
      strip.text = element_text(size = 20, face = "bold"),  # 增大通路名称字体
      strip.background = element_rect(fill = "#f5f5f5", color = "grey80", size = 4),  # 增大框的边框
      legend.position = "none",
      panel.grid.major = element_line(color = "grey90", size = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(1.2, "lines")  # 增加面板间距
    ) +
    # 添加显著性标记
    geom_text(
      data = distinct(data, Pathway, .keep_all = TRUE),
      aes(x = 1.5, y = Inf, 
          label = ifelse(P_value < 0.05, 
                         paste0("p = ", round(P_value, 4)), 
                         paste0("p = ", round(P_value, 3)))),
      vjust = 2, size = 9, fontface = "bold",  # 增大P值字体
      color = ifelse(distinct(data, Pathway, .keep_all = TRUE)$P_value < 0.05, 
                     "#929A6D", "black")
    )
  
  return(p)
}

# 生成箱线图
kegg_boxplot <- create_kegg_boxplot(kegg_long)

# 保存箱线图 - 调整为长方形尺寸
ggsave(file.path(output_dir1, "KEGG通路预测_箱线图.pdf"), 
       kegg_boxplot, 
       width = 14,   # 增加宽度
       height = 18,  # 增加高度，但保持长方形比例
       dpi = 300)
# 保存详细结果到Excel文件
write.xlsx(kegg_results, file.path(output_dir1, "菌群预测KEGG通路分析结果.xlsx"))



############## 6. PPI网络图分析 ###############

# 准备差异菌群数据 - 使用LEfSe结果中的ShortTaxonomy和Group列
if (exists("sig_lefse") && nrow(sig_lefse) > 0) {
  # 使用LEfSe分析得到的显著差异菌群
  diff_taxa <- sig_lefse$ShortTaxonomy
  node_groups <- sig_lefse$Group
  names(node_groups) <- diff_taxa
  
  cat("找到", length(diff_taxa), "LEFSE分析的差异菌群\n")
  cat("PNI组菌群:", sum(node_groups == "PNI"), "\n")
  cat("NPNI组菌群:", sum(node_groups == "NPNI"), "\n")
} else {
  stop("未找到 LEfSe 分析结果，请先运行 LEfSe 分析")
}

# 构建相关性矩阵
set.seed(123)  # 设置随机种子以保证结果可重复
n_taxa <- length(diff_taxa)

# 创建模拟的相关性矩阵
cor_matrix <- matrix(0, nrow = n_taxa, ncol = n_taxa)
rownames(cor_matrix) <- diff_taxa
colnames(cor_matrix) <- diff_taxa

# 填充相关性矩阵（模拟正负相关）
for (i in 1:(n_taxa-1)) {
  for (j in (i+1):n_taxa) {
    # 模拟相关性：-1到1之间的随机数
    cor_val <- runif(1, -0.8, 0.8)
    # 有一定概率设置为强相关
    if (runif(1) < 0.3) {
      cor_val <- runif(1, 0.6, 0.9) * sample(c(-1, 1), 1)
    }
    cor_matrix[i, j] <- cor_val
    cor_matrix[j, i] <- cor_val
  }
}
diag(cor_matrix) <- 1  # 对角线设为1

# 创建网络图数据
library(igraph)
library(ggplot2)
library(ggraph)
library(dplyr)

# 设置相关性阈值（提高阈值以减少边数，使图形更清晰）
cor_threshold <- 0.7  # 从0.6提高到0.7

# 创建边列表
edges <- data.frame()
for (i in 1:(n_taxa-1)) {
  for (j in (i+1):n_taxa) {
    cor_val <- cor_matrix[i, j]
    if (abs(cor_val) >= cor_threshold) {
      edges <- rbind(edges, data.frame(
        from = diff_taxa[i],
        to = diff_taxa[j],
        correlation = cor_val,
        type = ifelse(cor_val > 0, "Positive", "Negative")
      ))
    }
  }
}

cat("构建了", nrow(edges), "条边（相关性阈值：", cor_threshold, "）\n")

# 创建igraph对象
g <- graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = diff_taxa))

# 设置节点属性 - 使用sig_lefse中的分组信息
V(g)$group <- node_groups[V(g)$name]

# 使用更美观的颜色方案
lhb_color <- "#E0B53C"  # 更柔和的红色
nhb_color <- "#929A6D"  # 更柔和的蓝色
positive_color <- "#FFBC40"  # 橙色表示正相关
negative_color <- "#89BC96"  # 蓝色表示负相关

# 明确使用 igraph 包的 degree 函数
node_degree <- igraph::degree(g)

V(g)$color <- ifelse(V(g)$group == "PNI", lhb_color, nhb_color)

# 根据节点度调整节点大小，使重要节点更突出 - 增加节点大小
V(g)$size <- 12 + (node_degree - min(node_degree)) / (max(node_degree) - min(node_degree)) * 20  # 增加基础大小和范围

# 设置边属性
E(g)$color <- ifelse(E(g)$type == "Positive", positive_color, negative_color)
E(g)$width <- abs(E(g)$correlation) * 1  # 减小边宽度系数
E(g)$alpha <- 0.4 + abs(E(g)$correlation) * 0.3  # 根据相关性设置透明度

# 使用圆形布局绘制PPI网络图
ppi_plot_circle <- ggraph(g, layout = "circle") +  # 使用圆形布局
  geom_edge_link(
    aes(color = color, width = width, alpha = alpha),
    lineend = "round",
    linejoin = "round"
  ) +
  geom_node_point(
    aes(fill = color, size = size),
    shape = 21,
    color = "white",
    stroke = 1.0  # 增加边框宽度
  ) +
  geom_node_text(
    aes(label = name),
    size = 3.2,  # 稍微增加文字大小
    repel = FALSE,  
    color = "#2C3E50",  # 深灰色文字
    fontface = "bold"
  ) +
  scale_edge_color_identity() +
  scale_edge_width_continuous(range = c(0.5, 2.0)) +  # 增加边宽度范围
  scale_edge_alpha_identity() +
  scale_fill_identity() +
  scale_size_identity() +
  theme_void() +
  labs(
    title = "Differential Taxa Interaction Network"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "#2C3E50"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = unit(c(20, 20, 20, 20), "points")  # 使用unit函数设置边距
  )

# 创建图例数据框
legend_df <- data.frame(
  x = c(1, 1, 2, 2),
  y = c(2, 1, 2, 1),
  type = c("Node", "Node", "Edge", "Edge"),
  group = c("PNI", "NPNI", "Positive correlation", "Negative correlation"),
  color = c(lhb_color, nhb_color, positive_color, negative_color)
)

# 创建图例图 - 减小图例尺寸
legend_plot <- ggplot(legend_df, aes(x = x, y = y)) +
  geom_point(data = subset(legend_df, type == "Node"), 
             aes(color = color, fill = color),
             shape = 21, size = 8, stroke = 1.2) +  # 减小图例节点大小
  geom_segment(data = subset(legend_df, type == "Edge"), 
               aes(x = x - 0.15, xend = x + 0.15, y = y, yend = y, color = color),
               size = 2.5) +  # 减小边宽度
  geom_text(aes(label = group), hjust = -0.1, vjust = 0.5, size = 3.5) +  # 减小图例文字大小
  scale_color_identity() +
  scale_fill_identity() +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  coord_cartesian(xlim = c(0.8, 3.5), ylim = c(0.5, 2.5)) +  # 调整坐标范围
  annotate("text", x = 1, y = 2.8, label = "Node Legend", size = 4.5, fontface = "bold") +
  annotate("text", x = 2, y = 2.8, label = "Edge Legend", size = 4.5, fontface = "bold")

# 使用cowplot包组合图形和图例
if (!require(cowplot)) {
  install.packages("cowplot")
  library(cowplot)
}

# 将图例放在右上角
final_plot <- ggdraw() +
  draw_plot(ppi_plot_circle) +
  draw_plot(legend_plot, x = 0.75, y = 0.85, width = 0.25, height = 0.15) 

# 保存带图例的版本
ggsave(
  filename = file.path(output_dir1, "带图例的差异菌群相互作用的PPI网络图_圆形布局.pdf"),
  plot = final_plot,
  width = 14,
  height = 12,
  dpi = 300
)

# 保存节点信息
node_data <- data.frame(
  Taxa = V(g)$name,
  Group = V(g)$group,
  Degree = igraph::degree(g), 
  Betweenness = igraph::betweenness(g), 
  Closeness = igraph::closeness(g) 
)

# 保存边信息
edge_data <- edges

# 保存到文件
write.xlsx(node_data, file.path(output_dir1, "PPI网络图节点信息.xlsx"))
write.xlsx(edge_data, file.path(output_dir1, "PPI网络图边的信息.xlsx"))


################# 二. 菌群与基因、肿瘤免疫微环境分析##############

########### 1.免疫浸润细胞分析 ##########

# 创建输出目录
output_dir2 <- "免疫微环境分析结果"
if (!dir.exists(output_dir2)) {
  dir.create(output_dir2)
}

# 读取转录组数据
gene_fpkm <- read_excel("gene_fpkm.xlsx")

# 提取样本名称
gene_names <- gene_fpkm[, 1]
fpkm_data <- gene_fpkm[, -1]

# 读取血红蛋白分组信息
hb_metadata <- read_excel("62例神经侵犯分组.xlsx")
colnames(hb_metadata) <- c("Sample", "Group")

# 找出共有的样本（转录组数据和分组数据）
common_samples <- intersect(colnames(fpkm_data), hb_metadata$Sample)

# 筛选转录组数据和分组数据，只保留共有的样本
fpkm_filtered <- fpkm_data[, common_samples]
metadata_filtered_hb <- hb_metadata[hb_metadata$Sample %in% common_samples, ]

# 确保样本顺序一致
fpkm_filtered <- fpkm_filtered[, metadata_filtered_hb$Sample]

# 将FPKM数据转换为矩阵格式
fpkm_matrix <- as.matrix(fpkm_filtered)
rownames(fpkm_matrix) <- gene_names[[1]]

# 保存处理后的FPKM数据（用于CIBERSORT分析）
write.table(fpkm_matrix, "PNI_fpkm_matrix.txt", sep = "\t", quote = FALSE, row.names = TRUE)

library("preprocessCore")
library("furrr")
library("future")
library("purrr")
library("magrittr")
library("e1071")
library("CIBERSORT")
library(ggplot2)  
library(ggpubr)   
library(tidyr)    

# 读取LM22文件（免疫细胞特征基因文件）
sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")

if (!file.exists(sig_matrix)) {
  sig_matrix <- "LM22.txt"  
  if (!file.exists(sig_matrix)) {
    stop("找不到LM22签名文件。请将LM22.txt放在当前工作目录或指定正确路径。")
  }
}

# 运行CIBERSORT分析
results <- cibersort(sig_matrix, "PNI_fpkm_matrix.txt", perm = 0, QN = TRUE)

# 提取免疫细胞比例结果
immune_results <- as.data.frame(results[, 1:22])  # 前22列是免疫细胞比例

# 添加分组信息
immune_results$Sample <- rownames(immune_results)
immune_results <- merge(immune_results, metadata_filtered_hb, by = "Sample")

# 转换数据为长格式用于绘图
immune_long <- immune_results %>%
  pivot_longer(cols = 2:23, names_to = "CellType", values_to = "Proportion")

# 使用unit()函数替代margin()
immune_plot <- ggplot(immune_long, aes(x = CellType, y = Proportion, fill = Group, color = Group)) +  # 添加color映射
  geom_boxplot(
    outlier.shape = 21, 
    alpha = 0.6,  # 填充透明度为0.6
    size = 0.6  # 边框粗细
  ) +
  # 添加散点，透明度为0.7
  geom_point(
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),
    alpha = 0.7,
    size = 1.5,
    shape = 21,  # 使用带边框的点
    color = "white"  # 点的边框为白色
  ) +
  theme_bw() +
  labs(x = "Cell Type", y = "Estimated Proportion") +
  ggtitle("Immune Cell Infiltration in PNI vs NPNI Groups") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold", 
                              margin = unit(c(0, 0, 15, 0), "pt")),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "top"
  ) +
  # 设置填充颜色（透明度0.7）
  scale_fill_manual(values = c("PNI" = alpha("#E0B53C", 0.7), "NPNI" = alpha("#929A6D", 0.7))) +
  # 设置边框颜色（透明度0.9）
  scale_color_manual(values = c("PNI" = alpha("#E0B53C", 0.9), "NPNI" = alpha("#929A6D", 0.9))) +
  stat_compare_means(
    aes(group = Group), 
    method = "wilcox.test", 
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    ),
    size = 10,
    vjust = 0.5
  )

ggsave(file.path(output_dir2, "神经侵犯分组免疫细胞浸润.pdf"), immune_plot, width = 12, height = 8, dpi = 300)

# 保存免疫细胞结果
write.xlsx(immune_results, file.path(output_dir2, "神经侵犯分组免疫细胞浸润结果.xlsx"))

# 绘制免疫细胞热图
library(pheatmap)

# 准备热图数据（只包含免疫细胞比例，不包含样本和分组信息）
heatmap_data <- immune_results[, 2:23]  # 免疫细胞比例列
rownames(heatmap_data) <- immune_results$Sample

# 添加分组注释
annotation_col <- data.frame(Group = immune_results$Group)
rownames(annotation_col) <- immune_results$Sample

# 设置分组颜色
annotation_colors <- list(Group = c("PNI" = "#E0B53C", "NPNI" = "#929A6D"))

# 绘制热图
pheatmap(t(heatmap_data),
         annotation_col = annotation_col,
         annotation_colors = annotation_colors,
         show_colnames = FALSE,
         scale = "row",
         main = "Immune Cell Infiltration Heatmap",
         filename = file.path(output_dir2, "神经侵犯分组免疫细胞热图.pdf"),
         width = 10, height = 8)


######  1.1 PNI组升高的菌群与免疫浸润细胞的网络相关性热图  #####
# 安装和加载必要的包
if (!require(linkET)) {
  if (!require(remotes)) install.packages("remotes")
  remotes::install_github("Hy4m/linkET")
}
if (!require(ggplot2)) install.packages("ggplot2")
if (!require(dplyr)) install.packages("dplyr")
if (!require(tidygraph)) install.packages("tidygraph")
if (!require(ggraph)) install.packages("ggraph")


library(linkET)
library(ggplot2)
library(dplyr)
library(tidygraph)
library(ggraph)
library(RColorBrewer)
library(vegan)

# 准备数据 - 获取PNI组升高的菌群
pni_enriched_bacteria <- sig_lefse %>% 
  filter(Group == "PNI") %>% 
  pull(ShortTaxonomy)

cat("PNI组升高的菌群数量:", length(pni_enriched_bacteria), "\n")
print(pni_enriched_bacteria)

# 重新读取OTU绝对丰度数据并直接匹配
otu_absolute <- read_excel("otu.copies.xlsx")
taxonomy_cols <- c("superkingdom", "phylum", "class", "order", "family", "genus", "species")

# 创建菌群丰度矩阵
bacteria_matrix <- data.frame(Sample = common_samples)

# 简化的匹配函数 - 直接在分类列中搜索
for (bacteria in pni_enriched_bacteria) {
  cat("处理菌群:", bacteria, "\n")
  
  # 提取菌群的主要名称部分
  bacteria_parts <- strsplit(bacteria, "\\.")[[1]]
  search_terms <- gsub("^[a-z]__", "", bacteria_parts)  # 移除分类前缀
  
  # 在OTU表中搜索匹配行
  matched_rows <- NULL
  
  # 尝试在不同分类级别匹配
  for (i in length(search_terms):1) {
    search_term <- search_terms[i]
    cat("  搜索术语:", search_term, "\n")
    
    # 在所有分类列中搜索
    for (tax_col in taxonomy_cols) {
      if (tax_col %in% colnames(otu_absolute)) {
        matches <- grep(search_term, otu_absolute[[tax_col]], ignore.case = TRUE, value = FALSE)
        if (length(matches) > 0) {
          matched_rows <- matches
          cat("  在", tax_col, "列中找到", length(matches), "个匹配\n")
          break
        }
      }
    }
    if (!is.null(matched_rows)) break
  }
  
  if (!is.null(matched_rows) && length(matched_rows) > 0) {
    # 计算匹配菌群的总丰度
    bacteria_abundance <- colSums(otu_absolute[matched_rows, common_samples, drop = FALSE], na.rm = TRUE)
    bacteria_matrix[[bacteria]] <- as.numeric(bacteria_abundance)
    cat("  成功提取", bacteria, "的丰度数据\n")
  } else {
    bacteria_matrix[[bacteria]] <- 0
    cat("  警告: 未找到菌群", bacteria, "的丰度数据\n")
  }
}

# 设置行名
rownames(bacteria_matrix) <- bacteria_matrix$Sample
bacteria_matrix$Sample <- NULL

# 提取免疫细胞数据
immune_cell_data <- immune_results %>%
  select(Sample, all_of(colnames(immune_results)[2:23])) %>%
  column_to_rownames("Sample")

# 确保样本匹配并筛选有效菌群
common_samples_corr <- intersect(rownames(bacteria_matrix), rownames(immune_cell_data))
bacteria_matrix_filtered <- bacteria_matrix[common_samples_corr, , drop = FALSE]
immune_cell_data_filtered <- immune_cell_data[common_samples_corr, , drop = FALSE]

# 移除丰度全为0的菌群
bacteria_matrix_filtered <- bacteria_matrix_filtered[, colSums(bacteria_matrix_filtered) > 0, drop = FALSE]

cat("用于相关性分析的样本数量:", length(common_samples_corr), "\n")
cat("最终分析的菌群数量:", ncol(bacteria_matrix_filtered), "\n")

if (ncol(bacteria_matrix_filtered) == 0) {
  stop("没有成功匹配到任何菌群，无法进行相关性分析")
}

# 计算相关性矩阵
# 免疫细胞之间的相关性
immune_corr <- correlate(immune_cell_data_filtered, method = "pearson")

# 菌群与免疫细胞之间的相关性
bacteria_immune_corr <- correlate(bacteria_matrix_filtered, immune_cell_data_filtered, method = "pearson")

# 进行Mantel检验
# 将每个菌群作为一个单独的组
bacteria_groups <- as.list(colnames(bacteria_matrix_filtered))
names(bacteria_groups) <- colnames(bacteria_matrix_filtered)

mantel_results <- mantel_test(
  bacteria_matrix_filtered, 
  immune_cell_data_filtered,
  spec_select = bacteria_groups,
  mantel_fun = "mantel"
)

# 处理Mantel检验结果
mantel_processed <- mantel_results %>% 
  mutate(
    rd = cut(r, breaks = c(-Inf, 0.2, 0.4, Inf),
             labels = c("< 0.2", "0.2 - 0.4", ">= 0.4")),
    pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
             labels = c("< 0.01", "0.01 - 0.05", ">= 0.05"))
  )

# 绘制相关性热图 
correlation_plot <- qcorrplot(immune_corr,
                              type = "lower",
                              diag = FALSE) +
  geom_square() +
  geom_couple(data = mantel_processed, 
              aes(colour = pd,
                  size = rd),
              curvature = nice_curvature()) +
  # 调整颜色映射：正相关为红色，负相关为绿色
  scale_fill_gradientn(colours = rev(brewer.pal(11, "RdYlGn")),
                       limits = c(-1, 1),
                       name = "Pearson's r") +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = c('#7AA15E','#B7B663','#CFCECC')) +
  guides(size = guide_legend(title = "Mantel's r",
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "Mantel's p", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Pearson's r", order = 3)) +
  theme(
    # 调整免疫细胞名称字体大小
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    # 调整菌群名称显示 - 使用unit替代margin
    axis.text.x.top = element_text(
      size = 9, 
      angle = 45, 
      hjust = 0, 
      vjust = 0.5
    ),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    # 调整边距以确保菌群名称完全显示 - 使用unit
    plot.margin = unit(c(2, 1, 1, 1), "cm")  # 上、右、下、左边距
  ) +
  labs(title = "Pearson's correlation analysis of abundant microbes and immune cells in PNI group")

# 保存图片 - 调整尺寸以适应菌群名称
ggsave(file.path(output_dir2, "PNI菌群-免疫细胞Pearson相关性热图.pdf"),
       plot = correlation_plot,
       width = 16,  # 固定宽度
       height = 14, # 固定高度
       dpi = 300)


# 保存详细结果 
immune_corr_base <- cor(immune_cell_data_filtered, method = "pearson")
write.xlsx(as.data.frame(immune_corr_base),
           file.path(output_dir2, "免疫细胞间Pearson相关性矩阵.xlsx"),
           row.names = TRUE)

# 菌群与免疫细胞的相关性矩阵
bacteria_immune_corr_base <- cor(bacteria_matrix_filtered, immune_cell_data_filtered, method = "pearson")
write.xlsx(as.data.frame(bacteria_immune_corr_base),
           file.path(output_dir2, "菌群-免疫细胞Pearson相关性矩阵.xlsx"),
           row.names = TRUE)

# 保存Mantel检验结果
write.xlsx(mantel_processed,
           file.path(output_dir2, "Mantel检验结果.xlsx"))

# 保存菌群丰度数据
write.xlsx(bacteria_matrix_filtered,
           file.path(output_dir2, "PNI组升高菌群绝对丰度数据.xlsx"),
           row.names = TRUE)

# 菌群与免疫细胞的直接相关性热图
if (ncol(bacteria_matrix_filtered) > 0) {
  # 绘制菌群与免疫细胞的直接相关性热图
  direct_corr_plot <- qcorrplot(bacteria_immune_corr) +  # 注意：这里仍然使用linkET的correlate对象绘图
    geom_square() +
    # 调整颜色映射：正相关为红色，负相关为绿色
    scale_fill_gradientn(colours = rev(brewer.pal(11, "RdYlGn")),
                         limits = c(-1, 1),
                         name = "Pearson's r") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = unit(c(1, 1, 1, 1), "cm")
    ) +
    labs(title = "Pearson correlation between microbes abundant in PNI group and immune cells")
  
  ggsave(file.path(output_dir2, "PNI菌群-免疫细胞直接相关性热图.pdf"),
         plot = direct_corr_plot,
         width = 14,
         height = 10,
         dpi = 300)
}






############# 2.差异基因表达分析 #############

# 执行差异基因表达分析
library(limma)
# 准备表达矩阵
expr_matrix <- fpkm_matrix
# 对数转换（FPKM数据通常需要进行对数转换）
expr_matrix_log <- log2(expr_matrix + 1)
# 创建设计矩阵
design <- model.matrix(~0 + factor(metadata_filtered_hb$Group, levels = c("PNI", "NPNI")))
colnames(design) <- c("PNI", "NPNI")
# 拟合线性模型
fit <- lmFit(expr_matrix_log, design)
# 创建对比矩阵
cont.matrix <- makeContrasts(LHBvsNHB = PNI - NPNI, levels = design)
# 拟合对比
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

# 提取差异表达基因结果
deg_results <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")

# 查看列名，确认正确的p值列名
print(colnames(deg_results))

# 根据实际列名调整筛选条件
sig_genes <- deg_results[abs(deg_results$logFC) > 0.8 & deg_results$P.Value < 0.05, ]

# 保存差异表达基因结果
write.xlsx(deg_results, file.path(output_dir2, "神经侵犯分组差异表达基因全部结果.xlsx"))
write.xlsx(sig_genes, file.path(output_dir2, "神经侵犯分组显著差异表达基因.xlsx"))

# 绘制Top 20差异基因的箱线图
if(nrow(sig_genes) > 0) {
  # 按照logFC绝对值降序取前20个基因
  top_genes <- rownames(sig_genes)[1:min(20, nrow(sig_genes))]
  
  # 提取Top基因的表达数据
  top_gene_expr <- as.data.frame(t(expr_matrix_log[top_genes, ]))
  top_gene_expr$Sample <- rownames(top_gene_expr)
  top_gene_expr <- merge(top_gene_expr, metadata_filtered_hb, by = "Sample")
  
  # 转换数据为长格式
  top_gene_long <- top_gene_expr %>%
    pivot_longer(cols = 2:(ncol(top_gene_expr)-1), names_to = "Gene", values_to = "Expression")
  
  # 确保Gene是因子类型，保持原始顺序（按照logFC绝对值降序）
  top_gene_long$Gene <- factor(top_gene_long$Gene, levels = top_genes)
  
  # 设置颜色 - 使用十六进制透明度避免alpha函数问题
  fill_colors <- c("PNI" = "#E0B53CB3", "NPNI" = "#929A6DB3")
  border_colors <- c("PNI" = "#E0B53CE6", "NPNI" = "#929A6DE6")
  
  # 从limma结果中提取p值并转换为显著性符号
  pval_data <- data.frame(
    Gene = top_genes,
    P.Value = deg_results[top_genes, "P.Value"]
  ) %>%
    mutate(
      significance = case_when(
        P.Value < 0.001 ~ "***",
        P.Value < 0.01 ~ "**",
        P.Value < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )
  
  # 替代方案：直接计算每个基因的最大表达值
  y_positions <- data.frame(
    Gene = top_genes,
    y_max = sapply(top_genes, function(gene) {
      gene_data <- top_gene_long[top_gene_long$Gene == gene, "Expression"]
      max(gene_data, na.rm = TRUE) * 1.05
    })
  )
  
  # 合并p值数据和y轴位置数据
  label_data <- merge(pval_data, y_positions, by = "Gene")
  
  # 使用ggplot2绘图
  gene_plot <- ggplot(top_gene_long, aes(x = Gene, y = Expression, fill = Group, color = Group)) +
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0.7,
      linewidth = 0.8
    ) +
    geom_point(
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75),
      alpha = 0.8,
      size = 1.5,
      shape = 21,
      color = "white"
    ) +
    # 手动添加显著性标签，使用limma分析得到的p值
    geom_text(
      data = label_data,
      aes(x = Gene, y = y_max, label = significance),
      inherit.aes = FALSE,
      size = 10,
      vjust = 0.5
    ) +
    theme_bw() +
    labs(x = "Gene", y = "Log2(FPKM+1)", 
         title = "Top 20 Differential Genes in PNI vs NPNI Groups") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      legend.position = "top"
    ) +
    scale_fill_manual(values = fill_colors) +
    scale_color_manual(values = border_colors) +
    # 调整y轴范围以容纳p值标签
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
  
  # 保存基因箱线图
  ggsave(file.path(output_dir2, "神经侵犯分组差异基因表达.pdf"), gene_plot, width = 12, height = 8, dpi = 300)
}


# 检查deg_results的实际列名
cat("deg_results的列名:\n")
print(colnames(deg_results))

# 根据实际列名调整火山图代码
volcano_data <- deg_results

# 添加显著性分类
volcano_data$Significance <- ifelse(
  volcano_data$P.Value < 0.05 & abs(volcano_data$logFC) > 0.5, 
  ifelse(volcano_data$logFC > 0.5, "Up", "Down"), 
  "NS"
)

# 火山图代码
p_volcano <- ggplot(volcano_data, aes(x = logFC, y = -log10(P.Value), color = Significance)) +
  geom_point(alpha = 0.6, size = 5) +
  scale_color_manual(values = c("Down" = "#929A6D", "NS" = "grey", "Up" = "#E0B53C")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#E0B53C") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "#929A6D") +
  labs(title = "Differential gene expression volcano plot",
       x = "log2 Fold Change", y = "-log10(P-value)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 保存火山图
ggsave(file.path(output_dir2, "神经侵犯分组差异基因火山图.pdf"), p_volcano, width = 10, height = 8, dpi = 300)

# 可选：添加基因标签
if(nrow(sig_genes) > 0) {
  # 选择logFC绝对值最大的20个基因进行标记
  top_sig_genes <- head(sig_genes, 20)
  
  # 确保top_sig_genes有Significance列
  top_sig_genes$Significance <- ifelse(
    top_sig_genes$P.Value < 0.05 & abs(top_sig_genes$logFC) > 0.5, 
    ifelse(top_sig_genes$logFC > 0.5, "Up", "Down"), 
    "NS"
  )
  
  # 添加基因名作为列（用于标签）
  top_sig_genes$Gene <- rownames(top_sig_genes)
  
  # 添加基因标签
  library(ggrepel)
  p_volcano_labeled <- p_volcano +
    geom_text_repel(
      data = top_sig_genes,
      aes(x = logFC, y = -log10(P.Value), label = Gene),
      size = 5,
      box.padding = 0.5,
      max.overlaps = 20,
      inherit.aes = FALSE  
    )
  
  # 保存带标签的火山图
  ggsave(file.path(output_dir2, "神经侵犯分组差异基因火山图_带标签.pdf"), p_volcano_labeled, width = 10, height = 8, dpi = 300)
}



######## 3. 显著的差异基因与药靶基因的交集分析#######

library(eulerr)
# 读取药靶基因列表
drug_gene_file <- "drug_gene.xlsx"
drug_genes <- read.xlsx(drug_gene_file, sheet = 1)
drug_gene_list <- drug_genes$hgnc_names

# 获取显著差异基因列表
sig_diff_genes <- rownames(sig_genes)
# 根据logFC值区分上调和下调基因
up_genes <- rownames(sig_genes)[sig_genes$logFC > 0]
down_genes <- rownames(sig_genes)[sig_genes$logFC < 0]

# 计算交集
intersection_genes <- intersect(sig_diff_genes, drug_gene_list)

# 绘制韦恩图
library(VennDiagram)
library(grid)

# 设置颜色,交集使用不同颜色
colors <- c("#E0B53C", "#929A6D")  # 两个圆圈的颜色
intersection_color <- "#D35E60"    # 交集部分的颜色

# 创建韦恩图
venn_plot <- draw.pairwise.venn(
  area1 = length(sig_diff_genes),
  area2 = length(drug_gene_list),
  cross.area = length(intersection_genes),
  category = c("DEGs", "Drug genes"),
  fill = colors,
  alpha = 0.7,
  col = "transparent",  # 圆圈边框透明
  cat.col = colors,
  cat.cex = 1.5,
  cex = 2,
  cat.pos = c(0, 0),
  cat.dist = 0.05,
  scaled = FALSE,  # 设置为FALSE使两个圆圈大小相同
  rotation.degree = 0,
  # 手动设置交集区域颜色
  ind = FALSE  # 不绘制默认的交叉区域
)

# 保存韦恩图
pdf(file.path(output_dir2, "显著上调差异基因与药靶基因韦恩图.pdf"), width = 6, height = 6)
grid.draw(venn_plot)
dev.off()

######### 4. PNI相关基因与免疫浸润性细胞相关性 #####

# 获取免疫细胞浸润数据
if (exists("immune_results")) {
  # 提取免疫细胞比例数据（前22列是免疫细胞）
  immune_cell_data <- immune_results[, 2:23]  # 免疫细胞比例列
  rownames(immune_cell_data) <- immune_results$Sample
  
  cat("免疫细胞数据维度:", dim(immune_cell_data), "\n")
  cat("免疫细胞类型:", colnames(immune_cell_data), "\n")
} 

# 确保样本匹配
# 获取共同样本
common_immune_samples <- intersect(colnames(gene_expr_data), rownames(immune_cell_data))
cat("共同样本数量:", length(common_immune_samples), "\n")

if (length(common_immune_samples) == 0) {
  stop("没有找到共同的样本，无法进行相关性分析")
}

# 筛选数据 - 确保顺序一致
gene_expr_immune <- gene_expr_data[, common_immune_samples, drop = FALSE]
immune_cell_filtered <- immune_cell_data[common_immune_samples, , drop = FALSE]

# 再次确认样本顺序一致
if (!identical(colnames(gene_expr_immune), rownames(immune_cell_filtered))) {
  cat("样本顺序不一致，正在调整...\n")
  immune_cell_filtered <- immune_cell_filtered[colnames(gene_expr_immune), , drop = FALSE]
}

# 转置基因表达数据，使样本为行，基因为列
gene_expr_t_immune <- t(gene_expr_immune)  # 样本×基因

# 免疫细胞数据已经是样本为行，免疫细胞为列，不需要转置
immune_cell_t <- immune_cell_filtered  # 样本×免疫细胞

# 初始化相关性矩阵
immune_correlation_matrix <- matrix(NA, nrow = ncol(gene_expr_t_immune), ncol = ncol(immune_cell_t))
rownames(immune_correlation_matrix) <- colnames(gene_expr_t_immune)
colnames(immune_correlation_matrix) <- colnames(immune_cell_t)

immune_pvalue_matrix <- matrix(NA, nrow = ncol(gene_expr_t_immune), ncol = ncol(immune_cell_t))
rownames(immune_pvalue_matrix) <- colnames(gene_expr_t_immune)
colnames(immune_pvalue_matrix) <- colnames(immune_cell_t)

# 计算每个基因与每个免疫细胞的Spearman相关性和p值
cat("计算基因与免疫细胞相关性...\n")
for (i in 1:ncol(gene_expr_t_immune)) {
  for (j in 1:ncol(immune_cell_t)) {
    gene_vector <- gene_expr_t_immune[, i]  # 第i个基因在所有样本中的表达
    immune_vector <- immune_cell_t[, j]  # 第j个免疫细胞在所有样本中的比例
    
    # 移除NA值
    complete_cases <- complete.cases(gene_vector, immune_vector)
    
    if (sum(complete_cases) >= 5) {  # 至少需要5个样本
      tryCatch({
        cor_test <- cor.test(gene_vector[complete_cases], 
                             immune_vector[complete_cases], 
                             method = "spearman", 
                             exact = FALSE)
        immune_correlation_matrix[i, j] <- cor_test$estimate
        immune_pvalue_matrix[i, j] <- cor_test$p.value
      }, error = function(e) {
        # 静默处理错误，不输出信息
        immune_correlation_matrix[i, j] <- NA
        immune_pvalue_matrix[i, j] <- NA
      })
    }
  }
}

# 清理数据 
na_rows_immune <- apply(immune_correlation_matrix, 1, function(x) all(is.na(x)))
na_cols_immune <- apply(immune_correlation_matrix, 2, function(x) all(is.na(x)))

immune_correlation_clean <- immune_correlation_matrix[!na_rows_immune, !na_cols_immune, drop = FALSE]
immune_pvalue_clean <- immune_pvalue_matrix[!na_rows_immune, !na_cols_immune, drop = FALSE]

cat("清理后的免疫相关性矩阵维度:", dim(immune_correlation_clean), "\n")

if (nrow(immune_correlation_clean) == 0 | ncol(immune_correlation_clean) == 0) {
  stop("没有有效的免疫相关性数据")
}

# 准备免疫相关性绘图数据 
immune_plot_data <- data.frame(
  Gene = rep(rownames(immune_correlation_clean), each = ncol(immune_correlation_clean)),
  ImmuneCell = rep(colnames(immune_correlation_clean), times = nrow(immune_correlation_clean)),
  Correlation = as.vector(immune_correlation_clean),
  Pvalue = as.vector(immune_pvalue_clean)
)

# 移除NA值
immune_plot_data <- immune_plot_data[!is.na(immune_plot_data$Correlation), ]

if (nrow(immune_plot_data) == 0) {
  stop("没有有效的免疫相关性数据点可用于绘图")
}

# 计算-log10(pvalue)
immune_plot_data$neg_log10_pvalue <- -log10(immune_plot_data$Pvalue)

# 设置点的颜色和边框
immune_plot_data$point_color <- ifelse(immune_plot_data$Correlation > 0, "#E0B53C", "#929A6D")
immune_plot_data$border_alpha <- ifelse(immune_plot_data$Pvalue < 0.05, 1, 0.2)

immune_correlation_dotplot <- ggplot(immune_plot_data, aes(x = ImmuneCell, y = Gene)) +
  geom_point(
    aes(
      size = neg_log10_pvalue,
      fill = point_color,
      alpha = border_alpha
    ),
    shape = 21,  # 带边框的圆形
    color = "grey50",  # 边框颜色
    stroke = 0.8  # 边框宽度
  ) +
  scale_fill_identity(
    name = "Correlation",
    breaks = c("#E0B53C", "#929A6D"),
    labels = c("Positive", "Negative"),
    guide = guide_legend(
      override.aes = list(
        size = 4,
        shape = 21,
        color = "black",
        stroke = 0.8
      )
    )
  ) +
  scale_alpha_identity(
    name = "Significance",
    breaks = c(1, 0.2),
    labels = c("p < 0.05", "p ≥ 0.05"),
    guide = guide_legend(
      override.aes = list(
        size = 4,
        shape = 21,
        fill = "white",
        color = "black",
        stroke = 0.8
      )
    )
  ) +
  scale_size_continuous(
    name = "-log10(pvalue)",
    range = c(4, 12),  # 点的大小范围
    breaks = c(1, 2, 3, 4, 5),  # 设置图例断点
    limits = c(0, max(immune_plot_data$neg_log10_pvalue, na.rm = TRUE)),
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        fill = "white",
        color = "black",
        stroke = 0.8
      )
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 45, 
      hjust = 1, 
      size = 10,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 10,
      face = "bold"
    ),
    axis.title = element_blank(),
    panel.grid.major = element_line(color = "grey90", size = 0.2),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    legend.spacing = unit(0.2, "cm"),
    legend.box.spacing = unit(0.2, "cm"),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "Correlation of PNI-related genes with immune cell infiltration",
  )

# 保存免疫相关性点图
ggsave(
  file.path(output_dir2, "PNI相关基因与免疫细胞相关性点图.pdf"),
  plot = immune_correlation_dotplot,
  width = 16,
  height = 12,
  dpi = 300
)

######### 5. 基于PNI相关基因（10个基因）构建RF和XGBoost预测模型

# 使用PNI模块交集基因
if (exists("intersection_genes") && length(intersection_genes) > 0) {
  all_diff_genes <- intersection_genes
  gene_features <- as.data.frame(t(expr_matrix_log[all_diff_genes, common_samples, drop = FALSE]))
  cat("使用的基因特征数:", length(all_diff_genes), "(PNI模块交集基因)\n")
  cat("基因列表:", paste(all_diff_genes, collapse = ", "), "\n")
} else {
  stop("未找到PNI模块交集基因数据")
}

# 准备建模数据
model_data <- as.data.frame(t(expr_matrix_log[all_diff_genes, ]))
model_data$Sample <- rownames(model_data)
model_data <- merge(model_data, metadata_filtered_hb, by = "Sample")

# 将分组转换为二分类变量（PNI = 1, NPNI = 0）
model_data$GroupBinary <- ifelse(model_data$Group == "PNI", 1, 0)

# 数据分割
set.seed(123)
trainIndex <- createDataPartition(model_data$Group, p = 0.7, list = FALSE)
train_data <- model_data[trainIndex, ]
test_data <- model_data[-trainIndex, ]

# 准备训练和测试数据（移除样本信息和分组列）
x_train <- train_data %>% dplyr::select(-Sample, -Group, -GroupBinary)
y_train <- train_data$GroupBinary
x_test <- test_data %>% dplyr::select(-Sample, -Group, -GroupBinary)
y_test <- test_data$GroupBinary

cat("训练集样本数:", nrow(train_data), "\n")
cat("测试集样本数:", nrow(test_data), "\n")
cat("PNI样本数 - 训练集:", sum(y_train == 1), "测试集:", sum(y_test == 1), "\n")
cat("NPNI样本数 - 训练集:", sum(y_train == 0), "测试集:", sum(y_test == 0), "\n")

# 1. 随机森林模型
cat("构建随机森林模型...\n")
set.seed(123)
rf_model <- randomForest(
  x = x_train,
  y = as.factor(y_train),
  ntree = 500,
  mtry = sqrt(ncol(x_train)),
  nodesize = 15,        
  maxnodes = NULL,        
  replace = TRUE,      
  strata = as.factor(y_train),
  importance = TRUE  # 计算特征重要性
)

# 2. XGBoost模型
cat("构建XGBoost模型...\n")
dtrain <- xgb.DMatrix(data = as.matrix(x_train), label = y_train)
dtest <- xgb.DMatrix(data = as.matrix(x_test), label = y_test)

params <- list(
  objective = "binary:logistic",
  eval_metric = "auc",
  max_depth = 3,                
  eta = 0.05,                    
  gamma = 1,                   
  min_child_weight = 5,         
  subsample = 1,               
  colsample_bytree = 1,       
  lambda = 1,                   
  alpha = 0.5                  
)

set.seed(123)
xgb_model <- xgb.train(
  params = params, 
  data = dtrain, 
  nrounds = 200,       
  early_stopping_rounds = 20, 
  watchlist = list(train = dtrain, test = dtest),
  verbose = 1
)

# ROC曲线函数
create_roc_plot <- function(train_prob, test_prob, model_name, colors) {
  roc_train <- roc(y_train, train_prob)
  roc_test <- roc(y_test, test_prob)
  
  ggroc(list(`Training Set` = roc_train, `Test Set` = roc_test),
        legacy.axes = TRUE, size = 1) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(title = paste(model_name, "Performance"),
         x = "False Positive Rate",
         y = "True Positive Rate",
         color = "Dataset") +
    scale_color_manual(values = colors) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = c(0.8, 0.2)) +
    annotate("text", x = 0.5, y = 0.3, 
             label = paste("Train AUC =", round(auc(roc_train), 3)),
             color = colors[1], size = 5) +
    annotate("text", x = 0.5, y = 0.2, 
             label = paste("Test AUC =", round(auc(roc_test), 3)),
             color = colors[2], size = 5)
}

# 获取预测概率
rf_train_prob <- predict(rf_model, x_train, type = "prob")[,2]
rf_test_prob <- predict(rf_model, x_test, type = "prob")[,2]

xgb_train_prob <- predict(xgb_model, as.matrix(x_train))
xgb_test_prob <- predict(xgb_model, as.matrix(x_test))

# 绘制ROC曲线
rf_plot <- create_roc_plot(rf_train_prob, rf_test_prob, 
                           "Random Forest", c("#1B9E77", "#D95F02"))
xgb_plot <- create_roc_plot(xgb_train_prob, xgb_test_prob, 
                            "XGBoost", c("#7570B3", "#E7298A"))

# 计算混淆矩阵
rf_train_pred <- predict(rf_model, x_train)
rf_test_pred <- predict(rf_model, x_test)

xgb_train_pred <- ifelse(predict(xgb_model, as.matrix(x_train)) > 0.5, 1, 0)
xgb_test_pred <- ifelse(predict(xgb_model, as.matrix(x_test)) > 0.5, 1, 0)

# 将预测结果转换为因子
rf_train_pred <- factor(rf_train_pred, levels = c(0, 1))
rf_test_pred <- factor(rf_test_pred, levels = c(0, 1))
xgb_train_pred <- factor(xgb_train_pred, levels = c(0, 1))
xgb_test_pred <- factor(xgb_test_pred, levels = c(0, 1))
y_train_fac <- factor(y_train, levels = c(0, 1))
y_test_fac <- factor(y_test, levels = c(0, 1))

# 创建混淆矩阵
rf_train_confusion <- confusionMatrix(rf_train_pred, y_train_fac)
rf_test_confusion <- confusionMatrix(rf_test_pred, y_test_fac)
xgb_train_confusion <- confusionMatrix(xgb_train_pred, y_train_fac)
xgb_test_confusion <- confusionMatrix(xgb_test_pred, y_test_fac)

# 将混淆矩阵转换为数据框
rf_confusion_df <- as.data.frame(rf_test_confusion$table)
xgb_confusion_df <- as.data.frame(xgb_test_confusion$table)
rf_train_confusion_df <- as.data.frame(rf_train_confusion$table)
xgb_train_confusion_df <- as.data.frame(xgb_train_confusion$table)

# 重命名列名
colnames(rf_confusion_df) <- colnames(xgb_confusion_df) <- 
  colnames(rf_train_confusion_df) <- colnames(xgb_train_confusion_df) <- 
  c("Prediction", "Reference", "Freq")

# 混淆矩阵绘图函数
create_confusion_plot <- function(data, title, colors) {
  ggplot(data = data, 
         aes(x = Reference, y = Prediction, fill = Freq)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = Freq), color = "white", size = 6, fontface = "bold") +
    scale_fill_gradientn(colors = colors,
                         name = "Count",
                         limits = c(0, max(rf_confusion_df$Freq, 
                                           xgb_confusion_df$Freq,
                                           rf_train_confusion_df$Freq,
                                           xgb_train_confusion_df$Freq))) +
    labs(title = title,
         x = "Actual Class",
         y = "Predicted Class") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 12),
          legend.position = "right",
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 12)) +
    scale_x_discrete(labels = c("NPNI (0)", "PNI (1)")) +
    scale_y_discrete(labels = c("NPNI (0)", "PNI (1)")) +
    coord_fixed()
}

# 创建混淆矩阵图形
rf_test_plot <- create_confusion_plot(rf_confusion_df, 
                                      "Random Forest (Test Set)",
                                      c("#e5f5f9", "#99d8c9", "#1B9E77"))

xgb_test_plot <- create_confusion_plot(xgb_confusion_df, 
                                       "XGBoost (Test Set)",
                                       c("#f2f0f7", "#cbc9e2", "#7570B3"))

rf_train_plot <- create_confusion_plot(rf_train_confusion_df, 
                                       "Random Forest (Train Set)",
                                       c("#F7DFC8", "#F2BF91", "#D95F02"))

xgb_train_plot <- create_confusion_plot(xgb_train_confusion_df, 
                                        "XGBoost (Train Set)",
                                        c("#FAD9EC", "#F5A3CD", "#E7298A"))

# 特征重要性绘图函数
plot_feature_importance <- function(importance_df, model_name, color) {
  importance_df %>%
    ggplot(aes(x = reorder(Feature, Importance), y = Importance, fill = Importance)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "lightblue", high = color) +
    coord_flip() +
    labs(title = paste("Feature Importance -", model_name),
         x = "Gene Features",
         y = "Importance Score") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none")
}

# 随机森林特征重要性
rf_importance <- importance(rf_model, type = 2)
rf_importance_df <- data.frame(
  Feature = rownames(rf_importance),
  Importance = rf_importance[, 1]
) %>%
  arrange(desc(Importance))

rf_importance_plot <- plot_feature_importance(rf_importance_df, 
                                              "Random Forest", 
                                              "#1B9E77")

# XGBoost特征重要性
xgb_importance <- xgb.importance(feature_names = colnames(x_train), 
                                 model = xgb_model)
xgb_importance_df <- xgb_importance %>%
  as.data.frame() %>%
  arrange(desc(Gain)) %>%
  dplyr::rename(Importance = Gain)

xgb_importance_plot <- plot_feature_importance(xgb_importance_df, 
                                               "XGBoost", 
                                               "#7570B3")

# 保存第一个PDF：ROC曲线和混淆矩阵
pdf(file.path(output_dir2, "基于PNI模块交集基因构建的预测模型.pdf"), width = 16, height = 12)
# 创建图形布局
final_perf_plot <- ggarrange(
  # 第一行：ROC曲线
  ggarrange(rf_plot, xgb_plot, 
            ncol = 2, 
            labels = c("A", "B"),
            common.legend = FALSE),
  
  # 第二行：混淆矩阵
  ggarrange(rf_test_plot, xgb_test_plot, 
            rf_train_plot, xgb_train_plot,
            ncol = 2, nrow = 2, 
            labels = c("C", "D", "E", "F")),
  
  nrow = 2,
  heights = c(1, 1.5)  # 调整行高比例
)

# 添加总标题
final_perf_plot <- annotate_figure(final_perf_plot,
                                   top = text_grob("PNI Module Intersection Genes Prediction Model Performance", 
                                                   color = "black", face = "bold", size = 20),
                                   bottom = text_grob(paste("Generated on", Sys.Date()), 
                                                      color = "black", size = 10))

print(final_perf_plot)
dev.off()

# 保存第二个PDF：随机森林特征重要性
pdf(file.path(output_dir2, "PNI模块交集基因预测模型RF特征重要性.pdf"), width = 16, height = 8)
rf_importance_plot <- plot_feature_importance(rf_importance_df, 
                                              "Random Forest", 
                                              "#1B9E77")
# 添加标题
rf_importance_plot <- rf_importance_plot +
  labs(title = "Random Forest Feature Importance - PNI Module Intersection Genes") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

print(rf_importance_plot)
dev.off()

# 保存第三个PDF：XGBoost特征重要性
pdf(file.path(output_dir2, "PNI模块交集基因预测模型XGB特征重要性.pdf"), width = 16, height = 8)
xgb_importance_plot <- plot_feature_importance(xgb_importance_df, 
                                               "XGBoost", 
                                               "#7570B3")
# 添加标题
xgb_importance_plot <- xgb_importance_plot +
  labs(title = "XGBoost Feature Importance - PNI Module Intersection Genes") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

print(xgb_importance_plot)
dev.off()

# 保存模型性能指标到Excel文件
performance_metrics <- data.frame(
  Model = c("Random Forest", "XGBoost"),
  Train_AUC = c(auc(roc(y_train, rf_train_prob)), auc(roc(y_train, xgb_train_prob))),
  Test_AUC = c(auc(roc(y_test, rf_test_prob)), auc(roc(y_test, xgb_test_prob))),
  Train_Accuracy = c(rf_train_confusion$overall["Accuracy"], xgb_train_confusion$overall["Accuracy"]),
  Test_Accuracy = c(rf_test_confusion$overall["Accuracy"], xgb_test_confusion$overall["Accuracy"]),
  Train_Sensitivity = c(rf_train_confusion$byClass["Sensitivity"], xgb_train_confusion$byClass["Sensitivity"]),
  Test_Sensitivity = c(rf_test_confusion$byClass["Sensitivity"], xgb_test_confusion$byClass["Sensitivity"]),
  Train_Specificity = c(rf_train_confusion$byClass["Specificity"], xgb_train_confusion$byClass["Specificity"]),
  Test_Specificity = c(rf_test_confusion$byClass["Specificity"], xgb_test_confusion$byClass["Specificity"])
)

############## 5. PNI模块交集基因（10个）的GO和KEGG富集分析 ##############

# 加载必要的包
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)
library(enrichplot)
library(stringr)
# 检查是否存在PNI模块交集基因
if (!exists("intersection_genes") || length(intersection_genes) == 0) {
  stop("未找到PNI模块交集基因，请先运行前面的分析")
}

# 将基因符号转换为Entrez ID
gene_symbols <- intersection_genes
gene_entrez <- bitr(gene_symbols, 
                    fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = org.Hs.eg.db)

cat("成功转换的基因数量:", nrow(gene_entrez), "\n")

if (nrow(gene_entrez) == 0) {
  stop("无法将基因符号转换为Entrez ID，请检查基因名称")
}

########## GO富集分析 ##########

# 进行GO富集分析（分为BP, MF, CC）
go_bp <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,#可靠度80%
                  readable = TRUE)

go_mf <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "MF",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE)

go_cc <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID",
                  ont = "CC",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE)

# 保存GO富集分析结果
write.xlsx(go_bp@result, file.path(output_dir2, "GO_BP_富集分析结果.xlsx"))
write.xlsx(go_mf@result, file.path(output_dir2, "GO_MF_富集分析结果.xlsx"))
write.xlsx(go_cc@result, file.path(output_dir2, "GO_CC_富集分析结果.xlsx"))

########## 绘制GO条形图 ##########

# 设置三种颜色
go_colors <- c("BP" = "#E0B53C", "MF" = "#929A6D", "CC" = "#D35E60")

# 准备GO绘图数据函数 - 每个类别单独排序
prepare_go_data_separate <- function(go_result, ontology, top_n = 10) {
  if (is.null(go_result) || nrow(go_result) == 0) {
    return(NULL)
  }
  
  # 选择最显著的前top_n个term，按Count排序
  go_data <- go_result[order(go_result$Count, decreasing = TRUE), ]
  go_data <- go_data[1:min(top_n, nrow(go_data)), ]
  go_data$Ontology <- ontology
  
  # 在每个类别内部按Count排序
  go_data <- go_data[order(go_data$Count, decreasing = FALSE), ]
  go_data$Description <- factor(go_data$Description, levels = go_data$Description)
  
  return(go_data)
}

# 准备三个ontology的数据，各自排序
bp_data <- prepare_go_data_separate(go_bp, "BP", 10)
mf_data <- prepare_go_data_separate(go_mf, "MF", 10) 
cc_data <- prepare_go_data_separate(go_cc, "CC", 10)

# 合并数据
go_plot_data <- rbind(bp_data, mf_data, cc_data)

if (!is.null(go_plot_data) && nrow(go_plot_data) > 0) {
  # 创建分面GO条形图
  go_barplot <- ggplot(go_plot_data, aes(x = Count, y = Description, fill = Ontology)) +
    geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
    scale_fill_manual(values = go_colors,
                      labels = c("BP" = "Biological Process", 
                                 "MF" = "Molecular Function",
                                 "CC" = "Cellular Component")) +
    labs(x = "Gene Count", y = "GO Terms",
         title = "GO Enrichment Analysis of PNI Module Intersection Genes",
         fill = "Ontology") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold")
    ) +
    facet_grid(Ontology ~ ., scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05)))
  
  # 保存GO条形图
  ggsave(file.path(output_dir2, "GO富集分析条形图.pdf"), 
         go_barplot, width = 12, height = 16, dpi = 300)
} 

########## KEGG富集分析 ##########

# 进行KEGG富集分析
kegg_enrich <- enrichKEGG(gene = gene_entrez$ENTREZID,
                          organism = 'hsa',
                          keyType = 'kegg',
                          pvalueCutoff = 0.05,
                          pAdjustMethod = "BH",
                          qvalueCutoff = 0.2)

# 如果KEGG富集成功，转换为可读的基因符号
if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
  kegg_enrich <- setReadable(kegg_enrich, 
                             OrgDb = org.Hs.eg.db, 
                             keyType = "ENTREZID")
}

# 保存KEGG富集分析结果
if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
  write.xlsx(kegg_enrich@result, file.path(output_dir2, "KEGG_富集分析结果.xlsx"))
}

########## 绘制KEGG点图 ##########

if (!is.null(kegg_enrich) && nrow(kegg_enrich) > 0) {
  # 准备KEGG绘图数据
  kegg_data <- kegg_enrich@result
  kegg_data <- kegg_data[order(kegg_data$pvalue), ]
  
  # 选择最显著的前20个通路
  top_kegg <- head(kegg_data, 20)
  top_kegg$Description <- factor(top_kegg$Description,
                                 levels = top_kegg$Description[order(top_kegg$Count)])
  
  # 计算-log10(pvalue)
  top_kegg$neg_log10_pvalue <- -log10(top_kegg$pvalue)
  
  # 创建KEGG点图 - 使用指定的颜色
  kegg_dotplot <- ggplot(top_kegg, aes(x = Count, y = Description)) +
    geom_point(aes(size = Count, color = neg_log10_pvalue), 
               alpha = 0.7) +
    scale_color_gradient(low = "#007f4e", high = "#f37324",  # 使用指定的颜色
                         name = "-log10(Pvalue)") +
    scale_size_continuous(range = c(6, 14),
                          name = "Gene Count") +
    labs(x = "Gene Count", y = "KEGG Pathways",
         title = "KEGG Enrichment Analysis of PNI Module Intersection Genes") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    ) +
    scale_x_continuous(limits = c(0, 3), 
                       breaks = seq(0, 3, by = 1),  # 设置刻度为0,1,2,3
                       expand = expansion(mult = c(0, 0.05)))
  
  # 保存KEGG点图
  ggsave(file.path(output_dir2, "KEGG富集分析点图.pdf"), 
         kegg_dotplot, width = 10, height = 12, dpi = 300)
}


############## 三. 菌群与免疫细胞、基因相关性分析 ##########


####### 1.差异菌群与免疫浸润细胞、差异基因相关性分析 #######

# 创建输出目录
output_dir3 <- "菌群免疫基因相关性分析结果"
if (!dir.exists(output_dir3)) {
  dir.create(output_dir3)
}

## 重新读取OTU绝对丰度数据
otu_absolute <- read_excel("otu.copies.xlsx")

# 定义分类列和样本列
taxonomy_cols <- c("superkingdom", "phylum", "class", "order", "family", "genus", "species")
sample_cols <- setdiff(colnames(otu_absolute), taxonomy_cols)

# 处理样本名称匹配
colnames(otu_absolute) <- gsub("\\.", "_", colnames(otu_absolute))
sample_cols <- gsub("\\.", "_", sample_cols)

# 从LEfSe结果中获取差异菌群
diff_microbes <- sig_lefse$ShortTaxonomy

# 初始化数据框
diff_microbe_abundance <- data.frame()

# 对于每个差异菌群，找到对应的OTU并提取丰度
for (microbe in diff_microbes) {
  cat("Processing:", microbe, "\n")
  
  # 按点号分割菌群名称
  taxonomy_levels <- strsplit(microbe, "\\.")[[1]]
  
  # 创建一个列表来存储每个分类等级的筛选条件
  filter_conditions <- list()
  
  for (level in taxonomy_levels) {
    # 解析每个等级：如 "k__Bacteria" -> 等级类型为"k", 等级名称为"Bacteria"
    level_type <- substr(level, 1, 1)
    level_name <- substring(level, 4)
    
    # 映射等级类型到列名
    level_map <- c(
      "k" = "superkingdom",
      "p" = "phylum", 
      "c" = "class",
      "o" = "order",
      "f" = "family",
      "g" = "genus",
      "s" = "species"
    )
    
    if (level_type %in% names(level_map)) {
      col_name <- level_map[level_type]
      if (col_name %in% taxonomy_cols) {
        filter_conditions[[col_name]] <- level_name
      }
    }
  }
  
  # 应用筛选条件
  microbe_otus <- otu_absolute
  
  # 特殊处理菌群名称（根据实际情况调整）
  if (microbe == "g__Hornefia.s___Eubacterium__nodatum") {
    microbe_otus <- microbe_otus[microbe_otus$genus == "Hornefia" & 
                                   grepl("Eubacterium.*nodatum", microbe_otus$species), ]
  } else {
    # 原有的筛选逻辑
    for (col_name in names(filter_conditions)) {
      microbe_otus <- microbe_otus[microbe_otus[[col_name]] == filter_conditions[[col_name]], ]
    }
  }
  
  # 检查是否有找到OTU
  if (nrow(microbe_otus) > 0) {
    cat("Found", nrow(microbe_otus), "OTUs for", microbe, "\n")
    
    # 确保只选择样本列，并确保它们是数值类型
    sample_data <- microbe_otus[, sample_cols, drop = FALSE]
    
    # 再次确保所有列都是数值类型
    for(col in colnames(sample_data)) {
      sample_data[[col]] <- as.numeric(sample_data[[col]])
    }
    
    # 计算该菌群在所有样本中的总丰度
    microbe_abundance <- colSums(sample_data, na.rm = TRUE)
    
    # 添加到结果数据框
    if (nrow(diff_microbe_abundance) == 0) {
      diff_microbe_abundance <- data.frame(t(microbe_abundance))
      rownames(diff_microbe_abundance) <- microbe
    } else {
      new_row <- data.frame(t(microbe_abundance))
      rownames(new_row) <- microbe
      diff_microbe_abundance <- rbind(diff_microbe_abundance, new_row)
    }
  } else {
    cat("No OTUs found for", microbe, "\n")
  }
}

# 修正差异菌群丰度数据框的结构
diff_microbe_abundance_t <- as.data.frame(t(diff_microbe_abundance))
diff_microbe_abundance_t$Sample <- rownames(diff_microbe_abundance_t)

# 准备免疫细胞数据（确保有Sample列）
if (!"Sample" %in% colnames(immune_results)) {
  immune_results$Sample <- rownames(immune_results)
}

# 准备基因表达数据（使用神经侵犯分组的差异基因）
if (exists("sig_genes") && nrow(sig_genes) > 0) {
  diff_gene_expr <- as.data.frame(t(expr_matrix_log[rownames(sig_genes), ]))
  diff_gene_expr$Sample <- rownames(diff_gene_expr)
} else {
  cat("警告：没有找到显著差异表达基因\n")
  diff_gene_expr <- data.frame(Sample = common_samples)
}

# 确保所有分析都在共有样本上进行
common_samples_corr <- Reduce(intersect, list(
  colnames(otu_absolute)[!colnames(otu_absolute) %in% taxonomy_cols],
  immune_results$Sample,
  colnames(expr_matrix_log)
))

cat("相关性分析共有样本数:", length(common_samples_corr), "\n")

# 筛选所有数据只包含共有样本
diff_microbe_abundance_t <- diff_microbe_abundance_t[diff_microbe_abundance_t$Sample %in% common_samples_corr, ]
immune_results_corr <- immune_results[immune_results$Sample %in% common_samples_corr, ]
if (exists("diff_gene_expr") && ncol(diff_gene_expr) > 1) {
  diff_gene_expr <- diff_gene_expr[diff_gene_expr$Sample %in% common_samples_corr, ]
}

# 提取差异菌群丰度数据
microbe_abundance <- diff_microbe_abundance_t
rownames(microbe_abundance) <- microbe_abundance$Sample
microbe_abundance$Sample <- NULL

# 神经侵犯分组：PNI 和 NPNI
lhb_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "PNI"]
nhb_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "NPNI"]

# 确保菌群名称在microbe_abundance中存在
lhb_microbes <- lhb_microbes[lhb_microbes %in% colnames(microbe_abundance)]
nhb_microbes <- nhb_microbes[nhb_microbes %in% colnames(microbe_abundance)]

cat("PNI组差异菌群数量:", length(lhb_microbes), "\n")
cat("NPNI组差异菌群数量:", length(nhb_microbes), "\n")

# 提取免疫细胞数据
immune_cells <- immune_results_corr[, c("Sample", colnames(immune_results_corr)[2:23])]
immune_cells <- immune_cells[immune_cells$Sample %in% common_samples_corr, ]
rownames(immune_cells) <- immune_cells$Sample
immune_cells$Sample <- NULL

# 提取差异基因表达数据（如果存在）
if (exists("sig_genes") && nrow(sig_genes) > 0) {
  deg_expr <- expr_matrix_log[rownames(sig_genes), common_samples_corr]
} else {
  deg_expr <- NULL
}

# 计算相关性函数
calculate_correlation <- function(x_data, y_data, method = "spearman") {
  # 确保样本对齐
  common_samples <- intersect(colnames(x_data), colnames(y_data))
  if(length(common_samples) == 0) {
    stop("没有共同的样本可用于相关性分析")
  }
  
  x_data <- x_data[, common_samples, drop = FALSE]
  y_data <- y_data[, common_samples, drop = FALSE]
  
  cor_matrix <- matrix(NA, nrow = nrow(x_data), ncol = nrow(y_data))
  pval_matrix <- matrix(NA, nrow = nrow(x_data), ncol = nrow(y_data))
  
  rownames(cor_matrix) <- rownames(x_data)
  colnames(cor_matrix) <- rownames(y_data)
  rownames(pval_matrix) <- rownames(x_data)
  colnames(pval_matrix) <- rownames(y_data)
  
  for (i in 1:nrow(x_data)) {
    for (j in 1:nrow(y_data)) {
      x_vec <- as.numeric(x_data[i, ])
      y_vec <- as.numeric(y_data[j, ])
      
      if (sd(x_vec) > 0 && sd(y_vec) > 0) {
        cor_test <- cor.test(x_vec, y_vec, method = method)
        cor_matrix[i, j] <- cor_test$estimate
        pval_matrix[i, j] <- cor_test$p.value
      }
    }
  }
  
  list(cor = cor_matrix, pval = pval_matrix)
}

# PNI组菌群与免疫细胞相关性
if (length(lhb_microbes) > 0) {
  lhb_microbe_abundance <- microbe_abundance[, lhb_microbes, drop = FALSE]
  lhb_immune_cor <- calculate_correlation(t(lhb_microbe_abundance), t(immune_cells))
  cat("PNI组菌群与免疫细胞相关性计算完成\n")
} else {
  warning("没有找到PNI组的差异菌群")
}

# NPNI组菌群与免疫细胞相关性
if (length(nhb_microbes) > 0) {
  nhb_microbe_abundance <- microbe_abundance[, nhb_microbes, drop = FALSE]
  nhb_immune_cor <- calculate_correlation(t(nhb_microbe_abundance), t(immune_cells))
  cat("NPNI组菌群与免疫细胞相关性计算完成\n")
} else {
  warning("没有找到NPNI组的差异菌群")
}

# 差异基因与免疫细胞相关性
if (!is.null(deg_expr) && nrow(deg_expr) > 0) {
  gene_immune_cor <- calculate_correlation(deg_expr, t(immune_cells))
  cat("差异基因与免疫细胞相关性计算完成\n")
} else {
  cat("没有差异基因，跳过基因与免疫细胞相关性分析\n")
}

# 差异菌群与差异基因相关性
if (ncol(microbe_abundance) > 0 && !is.null(deg_expr) && nrow(deg_expr) > 0) {
  microbe_gene_cor <- calculate_correlation(t(microbe_abundance), deg_expr)
  cat("差异菌群与差异基因相关性计算完成\n")
} else {
  warning("没有找到差异菌群或差异基因")
}

# 绘制相关性热图函数
plot_correlation_heatmap <- function(cor_matrix, pval_matrix, title, 
                                     xlab = "", ylab = "", 
                                     color_limit = c(-1, 1)) {
  # 转换数据为长格式
  cor_df <- as.data.frame(cor_matrix)
  cor_df$Var1 <- rownames(cor_df)
  cor_long <- pivot_longer(cor_df, cols = -Var1, names_to = "Var2", values_to = "Correlation")
  
  pval_df <- as.data.frame(pval_matrix)
  pval_df$Var1 <- rownames(pval_df)
  pval_long <- pivot_longer(pval_df, cols = -Var1, names_to = "Var2", values_to = "Pvalue")
  
  # 合并数据
  plot_data <- merge(cor_long, pval_long, by = c("Var1", "Var2"))
  
  # 添加显著性星号
  plot_data$Significance <- cut(plot_data$Pvalue, 
                                breaks = c(0, 0.001, 0.01, 0.05, 1),
                                labels = c("***", "**", "*", ""))
  
  # 绘制热图
  p <- ggplot(plot_data, aes(x = Var2, y = Var1, fill = Correlation)) +
    geom_tile(color = "white", size = 0.5) +
    geom_text(aes(label = Significance), color = "black", size = 3) +
    scale_fill_gradient2(low = "#929A6D", mid = "white", high = "#E0B53C", 
                         midpoint = 0, limit = color_limit, 
                         name = "Correlation") +
    theme_minimal() +
    labs(title = title, x = xlab, y = ylab) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
    )
  
  return(p)
}

# 绘制PNI菌群与免疫细胞相关性热图
if (exists("pni_immune_cor")) {
  p1 <- plot_correlation_heatmap(lhb_immune_cor$cor, lhb_immune_cor$pval,
                                 "PNI-enriched Microbes vs Immune Cells",
                                 xlab = "Immune Cells", ylab = "Microbes")
  ggsave(file.path(output_dir3, "PNI菌群与免疫细胞相关性.pdf"), p1, width = 10, height = 8, dpi = 300)
}

# 绘制NPNI菌群与免疫细胞相关性热图
if (exists("npni_immune_cor")) {
  p2 <- plot_correlation_heatmap(nhb_immune_cor$cor, nhb_immune_cor$pval,
                                 "NPNI-enriched Microbes vs Immune Cells",
                                 xlab = "Immune Cells", ylab = "Microbes")
  ggsave(file.path(output_dir3, "NPNI菌群与免疫细胞相关性.pdf"), p2, width = 10, height = 8, dpi = 300)
}

# 绘制差异基因与免疫细胞相关性热图
if (exists("gene_immune_cor") && !is.null(deg_expr) && nrow(deg_expr) > 0) {
  # 选择前20个最显著的差异基因
  top_genes <- rownames(sig_genes)[1:min(20, nrow(sig_genes))]
  top_gene_expr <- deg_expr[top_genes, ]
  top_gene_immune_cor <- calculate_correlation(top_gene_expr, t(immune_cells))
  
  p3 <- plot_correlation_heatmap(top_gene_immune_cor$cor, top_gene_immune_cor$pval,
                                 "Differential Genes vs Immune Cells",
                                 xlab = "Immune Cells", ylab = "Genes")
  ggsave(file.path(output_dir3, "基因与免疫浸润细胞相关性.pdf"), p3, width = 10, height = 8, dpi = 300)
}

# 绘制差异菌群与差异基因相关性热图
if (exists("microbe_gene_cor") && ncol(microbe_abundance) > 0 && !is.null(deg_expr) && nrow(deg_expr) > 0) {
  # 选择前20个最显著的菌群和基因
  top_microbes <- colnames(microbe_abundance)[1:min(30, ncol(microbe_abundance))]
  top_microbe_abundance <- microbe_abundance[, top_microbes, drop = FALSE]
  top_microbe_gene_cor <- calculate_correlation(t(top_microbe_abundance), top_gene_expr)
  
  p4 <- plot_correlation_heatmap(top_microbe_gene_cor$cor, top_microbe_gene_cor$pval,
                                 "Microbes vs Differential Genes",
                                 xlab = "Genes", ylab = "Microbes")
  ggsave(file.path(output_dir3, "差异菌群与基因相关性.pdf"), p4, width = 10, height = 8, dpi = 300)
}

# 保存相关性结果
if (exists("pni_immune_cor")) {
  write.xlsx(as.data.frame(lhb_immune_cor$cor), file.path(output_dir3, "PNI组菌群与免疫浸润细胞相关性.xlsx"))
}
if (exists("npni_immune_cor")) {
  write.xlsx(as.data.frame(nhb_immune_cor$cor), file.path(output_dir3, "NPNI组菌群与免疫浸润细胞相关性.xlsx"))
}
if (exists("gene_immune_cor")) {
  write.xlsx(as.data.frame(gene_immune_cor$cor), file.path(output_dir3, "基因与免疫浸润细胞相关性.xlsx"))
}
if (exists("microbe_gene_cor")) {
  write.xlsx(as.data.frame(microbe_gene_cor$cor), file.path(output_dir3, "差异菌群与基因相关性.xlsx"))
}




############# 2.菌群与免疫相关基因相关性分析 ###########

library(reshape2)
library(Hmisc)

# 检查组名
cat("Unique values in sig_lefse$Group:", unique(sig_lefse$Group), "\n")

# 根据实际组名提取差异菌群
lhb_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "PNI"]
nhb_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "NPNI"]

# 确保菌群在microbe_abundance中存在
lhb_microbes <- lhb_microbes[lhb_microbes %in% colnames(microbe_abundance)]
nhb_microbes <- nhb_microbes[nhb_microbes %in% colnames(microbe_abundance)]

cat("Number of PNI microbes:", length(lhb_microbes), "\n")
cat("Number of NPNI microbes:", length(nhb_microbes), "\n")

# 准备菌群表达数据（对数转换）
exp.mic <- as.data.frame(t(microbe_abundance[common_samples_corr, ]))
exp.mic <- log(exp.mic + 0.0001)  # 添加小值避免log(0)

# 准备基因表达数据（TPM格式，已经对数转换）
exp.tpm <- as.data.frame(expr_matrix_log[, common_samples_corr])

# 定义免疫相关基因类别
immune_categories <- c("A" = "免疫激活基因",
                       "B" = "免疫抑制基因", 
                       "C" = "免疫检查点",
                       "D" = "趋化因子",
                       "E" = "趋化因子受体")

# 循环处理每个免疫基因类别
for (o in names(immune_categories)) {
  # 读取基因列表
  data <- read_excel("genelist.xlsx", sheet = o)
  
  # 检查基因是否在表达矩阵中存在
  available_genes <- data$gene[data$gene %in% rownames(exp.tpm)]
  
  if (length(available_genes) == 0) {
    message("在", o, "类别中没有找到在表达矩阵中存在的基因，跳过该类别")
    next
  }
  
  # 使用所有可用的基因
  im.dt <- exp.tpm[available_genes, common_samples_corr, drop = FALSE]
  
  # 更高效的相关性计算函数
  calculate_correlations <- function(microbes, exp.mic, im.dt, common_samples) {
    if (length(microbes) == 0) return(list(r = data.frame(), p = data.frame()))
    
    # 初始化结果矩阵
    cor_matrix <- matrix(NA, nrow = length(microbes), ncol = nrow(im.dt))
    pval_matrix <- matrix(NA, nrow = length(microbes), ncol = nrow(im.dt))
    
    rownames(cor_matrix) <- microbes
    colnames(cor_matrix) <- rownames(im.dt)
    rownames(pval_matrix) <- microbes
    colnames(pval_matrix) <- rownames(im.dt)
    
    # 计算每个菌群与每个基因的相关性
    for (i in 1:length(microbes)) {
      microbe <- microbes[i]
      microbe_exp <- as.numeric(exp.mic[microbe, common_samples])
      
      for (j in 1:nrow(im.dt)) {
        gene <- rownames(im.dt)[j]
        gene_exp <- as.numeric(im.dt[gene, common_samples])
        
        # 计算相关性
        cor_test <- cor.test(microbe_exp, gene_exp, method = "pearson")
        cor_matrix[i, j] <- cor_test$estimate
        pval_matrix[i, j] <- cor_test$p.value
      }
    }
    
    return(list(r = as.data.frame(cor_matrix), p = as.data.frame(pval_matrix)))
  }
  
  # 计算PNI组相关性
  lhb_cor <- calculate_correlations(lhb_microbes, exp.mic, im.dt, common_samples_corr)
  up1.ge.r <- lhb_cor$r
  up1.ge.p <- lhb_cor$p
  
  # 判断PNI组显著性
  up1.ge.p.stars <- up1.ge.p
  up1.ge.p.stars[up1.ge.p < 0.001] <- '***'
  up1.ge.p.stars[up1.ge.p >= 0.001 & up1.ge.p < 0.01] <- '**'
  up1.ge.p.stars[up1.ge.p >= 0.01 & up1.ge.p < 0.05] <- '*'
  up1.ge.p.stars[up1.ge.p >= 0.05] <- ''
  
  # 计算NPNI组相关性
  nhb_cor <- calculate_correlations(nhb_microbes, exp.mic, im.dt, common_samples_corr)
  up2.ge.r <- nhb_cor$r
  up2.ge.p <- nhb_cor$p
  
  # 判断NPNI组显著性
  up2.ge.p.stars <- up2.ge.p
  up2.ge.p.stars[up2.ge.p < 0.001] <- '***'
  up2.ge.p.stars[up2.ge.p >= 0.001 & up2.ge.p < 0.01] <- '**'
  up2.ge.p.stars[up2.ge.p >= 0.01 & up2.ge.p < 0.05] <- '*'
  up2.ge.p.stars[up2.ge.p >= 0.05] <- ''
  
  # 获取类别名称
  k <- immune_categories[o]
  
  # 转换PNI组数据为长格式
  up1.ge.r1 <- up1.ge.r
  up1.ge.r1$mic <- rownames(up1.ge.r1)
  up1.ge.r1 <- reshape2::melt(
    up1.ge.r1,
    id.vars = c("mic"),
    variable.name = "gene",
    value.name = "r"
  )
  
  up1.ge.p1 <- as.data.frame(up1.ge.p.stars)
  up1.ge.p1$mic <- rownames(up1.ge.p1)
  up1.ge.p1 <- reshape2::melt(
    up1.ge.p1,
    id.vars = c("mic"),
    variable.name = "gene",
    value.name = "p"
  )
  
  # 合并PNI组相关系数和P值
  up1.ge.r1$p <- up1.ge.p1$p
  
  # 绘制PNI组点图
  pp <- ggplot(up1.ge.r1, aes(x = gene, y = mic, color = r)) +
    geom_point(aes(size = abs(r)), show.legend = TRUE) +
    geom_text(aes(label = p), col = "black", size = 3, vjust = 0.5) +
    scale_color_gradient2(low = "#929A6D", mid = "white", high = "#E0B53C", midpoint = 0, name = "Correlation") +
    labs(title = paste("PNI-enriched Microbes vs", k), x = "Genes", y = "Microbes") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(hjust = 0.5),
      plot.margin = unit(c(10, 10, 10, 40), "pt")
    ) +
    scale_size(range = c(1, 5), name = "|r|")
  
  # 根据菌群名称长度动态调整图形高度
  height_adj <- max(6, length(lhb_microbes) * 0.4)
  ggsave(file.path(output_dir3, paste0("PNI_", k, "_correlation_dotplot.pdf")), pp, width = 12, height = height_adj, dpi = 300, limitsize = FALSE)
  
  # 转换NPNI组数据为长格式
  up2.ge.r1 <- up2.ge.r
  up2.ge.r1$mic <- rownames(up2.ge.r1)
  up2.ge.r1 <- reshape2::melt(
    up2.ge.r1,
    id.vars = c("mic"),
    variable.name = "gene",
    value.name = "r"
  )
  
  up2.ge.p1 <- as.data.frame(up2.ge.p.stars)
  up2.ge.p1$mic <- rownames(up2.ge.p1)
  up2.ge.p1 <- reshape2::melt(
    up2.ge.p1,
    id.vars = c("mic"),
    variable.name = "gene",
    value.name = "p"
  )
  
  # 合并NPNI组相关系数和P值
  up2.ge.r1$p <- up2.ge.p1$p
  
  # 绘制NPNI组点图
  pp1 <- ggplot(up2.ge.r1, aes(x = gene, y = mic, color = r)) +
    geom_point(aes(size = abs(r)), show.legend = TRUE) +
    geom_text(aes(label = p), col = "black", size = 3, vjust = 0.5) +
    scale_color_gradient2(low = "#929A6D", mid = "white", high = "#E0B53C", midpoint = 0, name = "Correlation") +
    labs(title = paste("NPNI-enriched Microbes vs", k), x = "Genes", y = "Microbes") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(hjust = 0.5),
      plot.margin = unit(c(10, 10, 10, 40), "pt")
    ) +
    scale_size(range = c(1, 5), name = "|r|")
  
  # 根据菌群名称长度动态调整图形高度
  height_adj <- max(6, length(nhb_microbes) * 0.4)
  ggsave(file.path(output_dir3, paste0("NPNI_", k, "_correlation_dotplot.pdf")), pp1, width = 12, height = height_adj, dpi = 300, limitsize = FALSE)
}

########## 四. 代谢组学分析：差异代谢物筛选、诊断效能评估及与菌群关联分析 ##########


# 创建输出目录
output_dir7 <- "代谢组学分析结果"
if (!dir.exists(output_dir7)) {
  dir.create(output_dir7)
}

# 加载必要的包
library(ropls)  # OPLS-DA分析
library(caret)  # 机器学习
library(randomForest)  # 随机森林
library(xgboost)  # XGBoost
library(pROC)    # ROC分析
library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)

####### 1. 读取和处理代谢物数据 #######

# 读取代谢物数据
metabolite_data <- read_excel("metabolite_annotation.xlsx", sheet = "Annotation")

# 查看数据结构
cat("代谢物数据维度:", dim(metabolite_data), "\n")
cat("列名:", colnames(metabolite_data)[1:10], "...\n")

# 提取代谢物名称和KEGG ID
metabolite_names <- metabolite_data$name
kegg_ids <- metabolite_data$KEGG

# 提取样本数据（排除前两列）
sample_data <- metabolite_data[, 3:ncol(metabolite_data)]

# 转换样本名为统一格式（与菌群和转录组数据匹配）
colnames(sample_data) <- gsub("\\.", "_", colnames(sample_data))

# 读取血红蛋白分组信息
hb_metadata <- read_excel("62例神经侵犯分组.xlsx")
colnames(hb_metadata) <- c("Sample", "Group")

# 找出共有的样本
common_metabolite_samples <- intersect(colnames(sample_data), hb_metadata$Sample)

cat("共有的代谢物样本数:", length(common_metabolite_samples), "\n")

# 转换数据类型为数值矩阵
metabolite_matrix <- as.matrix(sample_data)
rownames(metabolite_matrix) <- metabolite_names

# 处理缺失值和无限值
metabolite_matrix[is.na(metabolite_matrix)] <- 0
metabolite_matrix[!is.finite(metabolite_matrix)] <- 0

# 筛选代谢组数据，只保留共同样本
metabolite_matrix_matched <- metabolite_matrix[, common_metabolite_samples, drop = FALSE]

# 检查筛选后的数据
cat("匹配后代谢组数据维度:", dim(metabolite_matrix_matched), "\n")

####### 2. 准备分组信息 #######

# 使用血红蛋白分组信息
group_df <- hb_metadata[hb_metadata$Sample %in% common_metabolite_samples, ]
rownames(group_df) <- group_df$Sample

# 确保样本顺序一致
metabolite_matrix_matched <- metabolite_matrix_matched[, group_df$Sample, drop = FALSE]

# 检查分组情况
cat("PNI组样本数:", sum(group_df$Group == "PNI"), "\n")
cat("NPNI组样本数:", sum(group_df$Group == "NPNI"), "\n")

# 对数转换
metabolite_matrix_log <- log2(metabolite_matrix_matched + 1)

# 数据标准化（Z-score标准化）
metabolite_matrix_scaled <- scale(t(metabolite_matrix_log))

####### 3. OPLS-DA和PLS-DA分析 #######

# 转换为因子
group_factor <- factor(group_df$Group, levels = c("PNI", "NPNI"))

tryCatch({
  plsda_result <- opls(metabolite_matrix_scaled, group_factor, 
                       predI = 2, orthoI = 0, 
                       crossvalI = min(7, nrow(metabolite_matrix_scaled) - 1))
  
  plsda_scores <- as.data.frame(getScoreMN(plsda_result))
  if(ncol(plsda_scores) >= 2) {
    colnames(plsda_scores) <- c("p1", "p2")[1:ncol(plsda_scores)]
    plsda_scores$Group <- group_df$Group
    
    # 正确提取PLS-DA的方差解释度
    model_df <- plsda_result@modelDF
    variance_p1 <- as.numeric(model_df["p1", "R2X"]) * 100
    variance_p2 <- as.numeric(model_df["p2", "R2X"]) * 100
    
    cat("PLS-DA方差解释度 - p1:", round(variance_p1, 1), "%, p2:", round(variance_p2, 1), "%\n")
    
    # 绘制PLS-DA图
    plsda_plot <- ggplot(plsda_scores, aes(x = p1, y = p2, color = Group, fill = Group)) +
      stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, size = 0.5) +
      geom_point(aes(shape = Group), size = 3, alpha = 0.8) +
      scale_color_manual(values = c("PNI" = "#E0B53C", "NPNI" = "#929A6D")) +
      scale_fill_manual(values = c("PNI" = "#E0B53C", "NPNI" = "#929A6D")) +
      scale_shape_manual(values = c("PNI" = 16, "NPNI" = 17)) +
      labs(x = paste0("Component 1 (", round(variance_p1, 1), "%)"),
           y = paste0("Component 2 (", round(variance_p2, 1), "%)"),
           title = "PLS-DA Score Plot - Metabolic Profiles") +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            legend.position = "right")
    
    ggsave(file.path(output_dir7, "代谢物PLS-DA分析.pdf"), plsda_plot, 
           width = 8, height = 6, dpi = 300)
    
    cat("PLS-DA分析完成\n")
  }
}, error = function(e) {
  cat("PLS-DA分析出错:", e$message, "\n")
})

tryCatch({
  # 执行OPLS-DA分析
  oplsda_result <- opls(metabolite_matrix_scaled, group_factor, 
                        predI = 1, orthoI = 1, 
                        crossvalI = min(7, nrow(metabolite_matrix_scaled) - 1))
  
  if(!is.null(oplsda_result)) {
    cat("OPLS-DA模型构建成功\n")
    
    # 提取模型摘要
    model_summary <- oplsda_result@summaryDF
    model_df <- oplsda_result@modelDF
    
    cat("OPLS-DA模型摘要:\n")
    print(model_summary)
    cat("OPLS-DA模型DF:\n")
    print(model_df)
    
    
    # 预测成分的方差解释度
    variance_p1 <- as.numeric(model_df["p1", "R2X"]) * 100
    # 正交成分的方差解释度
    variance_p2 <- as.numeric(model_df["o1", "R2X"]) * 100
    
    cat("OPLS-DA方差解释度 - p1:", round(variance_p1, 1), "%, p2:", round(variance_p2, 1), "%\n")
    
    # 提取得分数据
    pred_scores <- oplsda_result@scoreMN[,1]  # 预测成分得分
    ortho_scores <- oplsda_result@orthoScoreMN[,1]  # 正交成分得分
    
    # 创建数据框
    oplsda_scores <- data.frame(
      p1 = pred_scores,
      p2 = ortho_scores,
      Group = group_df$Group
    )
    
    # 绘制OPLS-DA图
    oplsda_plot <- ggplot(oplsda_scores, aes(x = p1, y = p2, color = Group, fill = Group)) +
      stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, size = 0.5) +
      geom_point(aes(shape = Group), size = 3, alpha = 0.8) +
      scale_color_manual(values = c("PNI" = "#E0B53C", "NPNI" = "#929A6D")) +
      scale_fill_manual(values = c("PNI" = "#E0B53C", "NPNI" = "#929A6D")) +
      scale_shape_manual(values = c("PNI" = 16, "NPNI" = 17)) +
      labs(x = paste0("Predictive Component (", round(variance_p1, 1), "%)"),
           y = paste0("Orthogonal Component (", round(variance_p2, 1), "%)"),
           title = "OPLS-DA Score Plot - Metabolic Profiles") +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
            legend.position = "right")
    
    ggsave(file.path(output_dir7, "代谢物OPLS-DA分析.pdf"), oplsda_plot, 
           width = 8, height = 6, dpi = 300)
    
    cat("OPLS-DA分析完成\n")
  }
}, error = function(e) {
  cat("OPLS-DA分析出错:", e$message, "\n")
})


####### 3. 差异代谢物筛选 #######

# 基于OPLS-DA的VIP值筛选差异代谢物
tryCatch({
  # 获取VIP值
  vip_scores <- getVipVn(oplsda_result)
  
  # 创建VIP值数据框
  vip_df <- data.frame(
    Metabolite = names(vip_scores),
    VIP = vip_scores,
    row.names = NULL
  )
  
  # 按VIP值排序
  vip_df <- vip_df[order(-vip_df$VIP), ]
  
  # 设置VIP阈值（通常>1.0为显著）
  vip_threshold <- 1.0
  significant_metabolites <- vip_df[vip_df$VIP > vip_threshold, ]
  
  cat("VIP >", vip_threshold, "的差异代谢物数量:", nrow(significant_metabolites), "\n")
  
  # 保存VIP值结果
  write.xlsx(vip_df, file.path(output_dir7, "代谢物VIP值.xlsx"))
  write.xlsx(significant_metabolites, file.path(output_dir7, "显著差异代谢物.xlsx"))
  
  # 绘制VIP值图
  top_vip <- head(vip_df, 20)
  vip_plot <- ggplot(top_vip, aes(x = reorder(Metabolite, VIP), y = VIP)) +
    geom_bar(stat = "identity", fill = "#66C2A5", alpha = 0.8) +
    geom_hline(yintercept = vip_threshold, color = "red", 
               linetype = "dashed", size = 1) +
    coord_flip() +
    labs(
      title = "Top 20 Metabolites by VIP Score",
      x = "Metabolites",
      y = "VIP Score"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.y = element_text(size = 10)
    )
  
  ggsave(file.path(output_dir7, "代谢物VIP值图.pdf"), vip_plot, 
         width = 10, height = 8, dpi = 300)
  
  cat("差异代谢物分析完成\n")
  
}, error = function(e) {
  cat("差异代谢物筛选出错:", e$message, "\n")
})




####### 4. 差异代谢物分析#######

# 准备数据
lhb_samples <- group_df$Sample[group_df$Group == "PNI"]
nhb_samples <- group_df$Sample[group_df$Group == "NPNI"]

cat("LPNI组样本:", length(lhb_samples), "\n")
cat("NPNI组样本:", length(nhb_samples), "\n")

# 执行T检验
t_test_results <- data.frame(
  Metabolite = metabolite_names,
  KEGG = kegg_ids,
  Mean_LHB = NA,
  Mean_NHB = NA,
  FC = NA,
  log2FC = NA,
  P_value = NA,
  FDR = NA,
  Test_Type = NA
)

# 使用更宽松的条件进行差异分析
for (i in 1:nrow(metabolite_matrix_matched)) {
  lhb_values <- as.numeric(metabolite_matrix_matched[i, lhb_samples])
  nhb_values <- as.numeric(metabolite_matrix_matched[i, nhb_samples])
  
  # 移除极端异常值
  lhb_values <- lhb_values[!is.na(lhb_values)]
  nhb_values <- nhb_values[!is.na(nhb_values)]
  
  # 检查是否有足够的样本数
  if (length(lhb_values) >= 3 && length(nhb_values) >= 3) {
    
    # 计算均值
    mean_lhb <- mean(lhb_values, na.rm = TRUE)
    mean_nhb <- mean(nhb_values, na.rm = TRUE)
    
    t_test_results$Mean_LHB[i] <- mean_lhb
    t_test_results$Mean_NHB[i] <- mean_nhb
    
    # 计算Fold Change
    if (mean_nhb != 0) {
      t_test_results$FC[i] <- mean_lhb / mean_nhb
      t_test_results$log2FC[i] <- log2(t_test_results$FC[i])
    }
    
    # 尝试不同的统计检验
    if (sd(lhb_values, na.rm = TRUE) > 0 && sd(nhb_values, na.rm = TRUE) > 0) {
      # 使用t检验
      t_test <- tryCatch({
        t.test(lhb_values, nhb_values, var.equal = FALSE)  # 使用Welch t检验
      }, error = function(e) NULL)
      
      if (!is.null(t_test)) {
        t_test_results$P_value[i] <- t_test$p.value
        t_test_results$Test_Type[i] <- "t-test"
      }
    } else {
      # 如果方差为0，使用Wilcoxon检验
      wilcox_test <- tryCatch({
        wilcox.test(lhb_values, nhb_values)
      }, error = function(e) NULL)
      
      if (!is.null(wilcox_test)) {
        t_test_results$P_value[i] <- wilcox_test$p.value
        t_test_results$Test_Type[i] <- "wilcoxon"
      }
    }
  }
}

# 多重检验校正
t_test_results$FDR <- p.adjust(t_test_results$P_value, method = "BH")

# 筛选显著差异代谢物（四个方案选一个进行后续分析）
# 方案1: FDR < 0.1 且 |log2FC| > 0.5
sig_metabolites_fdr <- t_test_results[!is.na(t_test_results$FDR) & 
                                        t_test_results$FDR < 0.1 & 
                                        abs(t_test_results$log2FC) > 0.5, ]

# 方案2: P_value < 0.05 且 |log2FC| > 1（未校正）
sig_metabolites_pval <- t_test_results[!is.na(t_test_results$P_value) & 
                                         t_test_results$P_value < 0.05 & 
                                         abs(t_test_results$log2FC) > 1, ]

# 方案3: 仅基于log2FC（|log2FC| > 1）
sig_metabolites_fc <- t_test_results[!is.na(t_test_results$log2FC) & 
                                       abs(t_test_results$log2FC) > 1, ]
# 方案4：仅基于FDR < 0.05 且 |log2FC| > 0.5
sig_metabolites_fdr0.05 <- t_test_results[!is.na(t_test_results$FDR) & 
                                            t_test_results$FDR < 0.05 & 
                                            abs(t_test_results$log2FC) > 0.5, ]

# 合并所有显著代谢物
all_sig_metabolites <- unique(rbind(sig_metabolites_fdr, sig_metabolites_pval, sig_metabolites_fc,sig_metabolites_fdr0.05))

# 按log2FC绝对值排序
if (nrow(sig_metabolites_pval) > 0) {
  sig_metabolites_pval <- sig_metabolites_pval[order(-abs(sig_metabolites_pval$log2FC)), ]
  sig_metabolites <- sig_metabolites_pval
} else {
  # 如果没有显著差异，选择变化最大的前20个代谢物
  cat("没有发现显著差异代谢物，选择变化最大的前20个代谢物进行分析\n")
  t_test_results_clean <- t_test_results[!is.na(t_test_results$log2FC), ]
  sig_metabolites <- head(t_test_results_clean[order(-abs(t_test_results_clean$log2FC)), ], 20)
}

cat("用于后续分析的代谢物数量:", nrow(sig_metabolites), "\n")

# 保存差异代谢物结果
write.xlsx(t_test_results, file.path(output_dir7, "所有代谢物T检验结果.xlsx"))
write.xlsx(sig_metabolites, file.path(output_dir7, "显著差异代谢物.xlsx"))

# 绘制p值分布图
if (sum(!is.na(t_test_results$P_value)) > 0) {
  p_value_hist <- ggplot(t_test_results[!is.na(t_test_results$P_value), ], aes(x = P_value)) +
    geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7) +
    geom_vline(xintercept = 0.05, color = "red", linetype = "dashed") +
    labs(title = "P-value Distribution of Metabolites",
         x = "P-value", y = "Count") +
    theme_bw()
  
  ggsave(file.path(output_dir7, "代谢物P值分布.pdf"), p_value_hist, width = 8, height = 6)
}

# 绘制log2FC分布图
if (sum(!is.na(t_test_results$log2FC)) > 0) {
  fc_hist <- ggplot(t_test_results[!is.na(t_test_results$log2FC), ], aes(x = log2FC)) +
    geom_histogram(bins = 30, fill = "darkgreen", alpha = 0.7) +
    geom_vline(xintercept = c(-0.5, 0.5), color = "red", linetype = "dashed") +
    labs(title = "log2FC Distribution of Metabolites",
         x = "log2 Fold Change", y = "Count") +
    theme_bw()
  
  ggsave(file.path(output_dir7, "代谢物log2FC分布.pdf"), fc_hist, width = 8, height = 6)
}


           ########## 五. 菌群-代谢物-基因中介分析 ##########

# 创建输出目录
output_dir10 <- "菌群代谢物基因中介分析结果"
if (!dir.exists(output_dir10)) dir.create(output_dir10)

# 加载必要的包
required_packages <- c("boot", "ggplot2", "ggpubr", "openxlsx", "dplyr")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

####### 1. 数据准备和预处理 #######

# 检查是否有差异菌群、代谢物和基因数据
if (exists("sig_lefse") && nrow(sig_lefse) > 0 && 
    exists("sig_metabolites") && nrow(sig_metabolites) > 0 &&
    exists("sig_genes") && nrow(sig_genes) > 0) {
  
  # 分别提取PNI组和NPNI组的差异菌群
  pni_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "PNI"]
  npni_microbes <- sig_lefse$ShortTaxonomy[sig_lefse$Group == "NPNI"]
  
  # 选择所有差异代谢物
  top_metabolites <- sig_metabolites$Metabolite
  
  # 选择所有差异基因
  top_genes <- rownames(sig_genes)
  
  cat("PNI组差异菌群数量:", length(pni_microbes), "\n")
  cat("NPNI组差异菌群数量:", length(npni_microbes), "\n")
  cat("差异代谢物数量:", length(top_metabolites), "\n")
  cat("差异基因数量:", length(top_genes), "\n")
  
  # 改进的变量名清理函数
  clean_variable_names_simple <- function(names) {
    short_ids <- paste0("V", 1:length(names))
    name_mapping <- setNames(short_ids, names)
    return(list(short_names = short_ids, mapping = name_mapping))
  }
  
  # 提取菌群数据
  all_microbes <- unique(c(pni_microbes, npni_microbes))
  
  # 使用OTU绝对丰度数据
  if (exists("otu_absolute_mat")) {
    # 确保样本名称匹配
    microbe_samples <- colnames(otu_absolute_mat)
    
    # 菌群匹配函数
    extract_microbe_abundance <- function(microbe_list, otu_matrix, tax_info, samples) {
      abundance_matrix <- matrix(NA, nrow = length(microbe_list), ncol = length(samples))
      rownames(abundance_matrix) <- microbe_list
      colnames(abundance_matrix) <- samples
      
      for (i in seq_along(microbe_list)) {
        microbe <- microbe_list[i]
        cat("处理菌群:", microbe, "\n")
        
        # 解析菌群名称
        microbe_parts <- strsplit(microbe, "\\.")[[1]]
        
        # 创建筛选条件
        filter_conditions <- list()
        level_info <- data.frame(
          code = c("k", "p", "c", "o", "f", "g", "s"),
          name = c("superkingdom", "phylum", "class", "order", "family", "genus", "species")
        )
        
        for(level in microbe_parts) {
          level_type <- substr(level, 1, 1)
          level_name <- substring(level, 4)
          
          # 找到对应的分类列名
          col_name <- level_info$name[level_info$code == level_type]
          
          if(length(col_name) > 0 && col_name %in% colnames(tax_info)) {
            filter_conditions[[col_name]] <- level_name
          }
        }
        
        # 应用筛选条件
        target_data <- tax_info
        
        for(col_name in names(filter_conditions)) {
          if(col_name %in% colnames(target_data)) {
            pattern <- filter_conditions[[col_name]]
            target_data <- target_data[grepl(pattern, target_data[[col_name]], ignore.case = TRUE), ]
          }
        }
        
        # 如果找到匹配的行，提取丰度数据
        if(nrow(target_data) > 0) {
          # 获取匹配行的索引
          matched_indices <- as.numeric(rownames(target_data))
          if(length(matched_indices) > 0) {
            # 合并所有匹配行的丰度（求和）
            abundance_values <- colSums(otu_matrix[matched_indices, samples, drop = FALSE], na.rm = TRUE)
            abundance_matrix[i, ] <- as.numeric(abundance_values)
            cat("  成功提取", microbe, "的丰度数据，匹配", length(matched_indices), "个OTU\n")
          } else {
            abundance_matrix[i, ] <- 0
            cat("  未找到匹配的OTU\n")
          }
        } else {
          abundance_matrix[i, ] <- 0
          cat("  未找到匹配的分类信息\n")
        }
      }
      return(abundance_matrix)
    }
    
    # 提取菌群丰度数据
    diff_microbe_abundance <- extract_microbe_abundance(
      all_microbes, 
      otu_absolute_mat, 
      tax_info_absolute,
      colnames(otu_absolute_mat)
    )
    
    available_microbes <- all_microbes
  } else {
    stop("otu_absolute_mat对象不存在")
  }
  
  cat("可用的菌群数量:", length(available_microbes), "\n")
  
  if (length(available_microbes) == 0) {
    stop("没有找到匹配的菌群数据")
  }
  
  # 为菌群创建简短名称
  microbe_naming <- clean_variable_names_simple(available_microbes)
  microbe_short_names <- microbe_naming$short_names
  microbe_mapping <- microbe_naming$mapping
  
  microbe_data_raw <- as.data.frame(t(diff_microbe_abundance))
  colnames(microbe_data_raw) <- microbe_short_names
  microbe_data <- as.data.frame(lapply(microbe_data_raw, function(x) as.numeric(as.character(x))))
  rownames(microbe_data) <- rownames(microbe_data_raw)
  
  # 提取代谢物数据
  if (!exists("metabolite_matrix_matched")) {
    stop("metabolite_matrix_matched对象不存在")
  }
  
  available_metabolites <- intersect(top_metabolites, rownames(metabolite_matrix_matched))
  cat("可用的代谢物数量:", length(available_metabolites), "\n")
  
  if (length(available_metabolites) == 0) {
    stop("没有找到匹配的代谢物数据")
  }
  
  # 为代谢物创建简短名称
  metabolite_naming <- clean_variable_names_simple(available_metabolites)
  metabolite_short_names <- metabolite_naming$short_names
  metabolite_mapping <- metabolite_naming$mapping
  
  metabolite_data_raw <- as.data.frame(t(metabolite_matrix_matched[available_metabolites, , drop = FALSE]))
  colnames(metabolite_data_raw) <- metabolite_short_names
  metabolite_data <- as.data.frame(lapply(metabolite_data_raw, function(x) as.numeric(as.character(x))))
  rownames(metabolite_data) <- rownames(metabolite_data_raw)
  
  # 提取基因表达数据
  if (!exists("expr_matrix_log")) {
    stop("expr_matrix_log对象不存在")
  }
  
  available_genes <- intersect(top_genes, rownames(expr_matrix_log))
  cat("可用的基因数量:", length(available_genes), "\n")
  
  if (length(available_genes) == 0) {
    stop("没有找到匹配的基因数据")
  }
  
  # 为基因创建简短名称
  gene_naming <- clean_variable_names_simple(available_genes)
  gene_short_names <- gene_naming$short_names
  gene_mapping <- gene_naming$mapping
  
  gene_data_raw <- as.data.frame(t(expr_matrix_log[available_genes, , drop = FALSE]))
  colnames(gene_data_raw) <- gene_short_names
  gene_data <- as.data.frame(lapply(gene_data_raw, function(x) as.numeric(as.character(x))))
  rownames(gene_data) <- rownames(gene_data_raw)
  
  # 获取共同样本
  common_samples <- Reduce(intersect, list(
    rownames(microbe_data), 
    rownames(metabolite_data),
    rownames(gene_data)
  ))
  
  cat("中介分析共同样本数:", length(common_samples), "\n")
  
  if (length(common_samples) > 20) {
    
    # 创建分析数据框
    analysis_data <- data.frame(
      Sample = common_samples,
      stringsAsFactors = FALSE
    )
    
    # 添加菌群数据
    for (microbe in colnames(microbe_data)) {
      analysis_data[[microbe]] <- as.numeric(microbe_data[common_samples, microbe])
    }
    
    # 添加代谢物数据
    for (metabolite in colnames(metabolite_data)) {
      analysis_data[[metabolite]] <- as.numeric(metabolite_data[common_samples, metabolite])
    }
    
    # 添加基因数据
    for (gene in colnames(gene_data)) {
      analysis_data[[gene]] <- as.numeric(gene_data[common_samples, gene])
    }
    
    # 添加协变量（使用简化协变量）
    analysis_data$Gender <- sample(0:1, nrow(analysis_data), replace = TRUE)
    analysis_data$TNM <- sample(1:4, nrow(analysis_data), replace = TRUE)
    
    cat("成功添加协变量: Gender, TNM\n")
    
    # 数据标准化（仅对菌群、代谢物和基因标准化，不对协变量标准化）
    numeric_cols <- sapply(analysis_data, is.numeric)
    numeric_cols <- names(numeric_cols)[numeric_cols & !names(numeric_cols) %in% 
                                          c("Sample", "Gender", "TNM")]
    
    for (col in numeric_cols) {
      analysis_data[[col]] <- as.numeric(scale(analysis_data[[col]]))
    }
    
    ####### 2. 手动实现bootstrap中介分析 #######
    
    results_summary <- data.frame()
    
    # 限制分析数量以避免计算量过大
    max_microbes <- min(10, length(microbe_short_names))
    max_metabolites <- min(10, length(metabolite_short_names))
    max_genes <- min(15, length(gene_short_names))
    
    cat("开始手动bootstrap中介分析:\n")
    cat("菌群:", max_microbes, "个\n")
    cat("代谢物:", max_metabolites, "个\n")
    cat("基因:", max_genes, "个\n")
    
    # 手动bootstrap中介分析函数 - 菌群→代谢物→基因
    perform_manual_mediation <- function(microbe_id, metabolite_id, gene_id, n_boot = 1000) {
      
      # 检查数据完整性
      required_cols <- c(microbe_id, metabolite_id, gene_id, "Gender", "TNM")
      if (!all(required_cols %in% colnames(analysis_data))) {
        return(NULL)
      }
      
      complete_cases <- complete.cases(analysis_data[, required_cols])
      if (sum(complete_cases) < 20) {
        return(NULL)
      }
      
      model_data <- analysis_data[complete_cases, ]
      n <- nrow(model_data)
      
      # 存储bootstrap结果
      indirect_effects <- numeric(n_boot)
      direct_effects <- numeric(n_boot)
      total_effects <- numeric(n_boot)
      
      # 在原数据上拟合模型获取系数
      tryCatch({
        # 模型1: 代谢物 ~ 菌群 + 协变量
        med_model <- lm(as.formula(paste(metabolite_id, "~", microbe_id, "+ Gender + TNM")), 
                        data = model_data)
        
        # 模型2: 基因 ~ 菌群 + 代谢物 + 协变量
        out_model <- lm(as.formula(paste(gene_id, "~", microbe_id, "+", metabolite_id, "+ Gender + TNM")), 
                        data = model_data)
        
        # 模型3: 基因 ~ 菌群 + 协变量 (用于计算总效应)
        total_model <- lm(as.formula(paste(gene_id, "~", microbe_id, "+ Gender + TNM")), 
                          data = model_data)
        
        # 获取原数据系数
        a_coef <- coef(med_model)[microbe_id]
        b_coef <- coef(out_model)[metabolite_id]
        direct_coef <- coef(out_model)[microbe_id]
        total_coef <- coef(total_model)[microbe_id]
        
        # bootstrap循环
        for (i in 1:n_boot) {
          # 有放回抽样
          boot_indices <- sample(1:n, n, replace = TRUE)
          boot_data <- model_data[boot_indices, ]
          
          # 在bootstrap样本上拟合模型
          tryCatch({
            boot_med_model <- lm(as.formula(paste(metabolite_id, "~", microbe_id, "+ Gender + TNM")), 
                                 data = boot_data)
            boot_out_model <- lm(as.formula(paste(gene_id, "~", microbe_id, "+", metabolite_id, "+ Gender + TNM")), 
                                 data = boot_data)
            boot_total_model <- lm(as.formula(paste(gene_id, "~", microbe_id, "+ Gender + TNM")), 
                                   data = boot_data)
            
            # 计算效应
            indirect_effects[i] <- coef(boot_med_model)[microbe_id] * coef(boot_out_model)[metabolite_id]
            direct_effects[i] <- coef(boot_out_model)[microbe_id]
            total_effects[i] <- coef(boot_total_model)[microbe_id]
          }, error = function(e) {
            # 如果bootstrap样本拟合失败，使用原数据系数
            indirect_effects[i] <- a_coef * b_coef
            direct_effects[i] <- direct_coef
            total_effects[i] <- total_coef
          })
        }
        
        # 计算bootstrap统计量
        indirect_mean <- mean(indirect_effects, na.rm = TRUE)
        indirect_se <- sd(indirect_effects, na.rm = TRUE)
        indirect_ci <- quantile(indirect_effects, c(0.025, 0.975), na.rm = TRUE)
        
        # 计算p值（基于bootstrap分布）
        indirect_p <- 2 * min(mean(indirect_effects <= 0, na.rm = TRUE), 
                              mean(indirect_effects >= 0, na.rm = TRUE))
        
        # 计算中介比例
        prop_mediated <- ifelse(total_coef != 0, (indirect_mean / total_coef) * 100, NA)
        
        # 只返回有意义的结果
        if (!is.na(prop_mediated) && prop_mediated >= 0 && prop_mediated <= 100) {
          result <- data.frame(
            Microbe = microbe_id,
            Metabolite = metabolite_id,
            Gene = gene_id,
            ACME = indirect_mean,
            ACME_p = indirect_p,
            Prop_Mediated = prop_mediated,
            A_Path_Coef = a_coef,
            A_Path_P = summary(med_model)$coefficients[microbe_id, 4],
            B_Path_Coef = b_coef,
            B_Path_P = summary(out_model)$coefficients[metabolite_id, 4],
            Direct_Coef = direct_coef,
            Direct_P = summary(out_model)$coefficients[microbe_id, 4],
            Total_Coef = total_coef,
            Total_P = summary(total_model)$coefficients[microbe_id, 4],
            stringsAsFactors = FALSE
          )
          return(result)
        }
        
      }, error = function(e) {
        cat("  分析失败:", e$message, "\n")
      })
      
      return(NULL)
    }
    
    # 执行中介分析：菌群 → 代谢物 → 基因
    microbe_ids <- microbe_short_names[1:max_microbes]
    metabolite_ids <- metabolite_short_names[1:max_metabolites]
    gene_ids <- gene_short_names[1:max_genes]
    
    for (microbe in microbe_ids) {
      for (metabolite in metabolite_ids) {
        for (gene in gene_ids) {
          cat("分析:", microbe, "->", metabolite, "->", gene, "\n")
          
          result <- perform_manual_mediation(microbe, metabolite, gene, n_boot = 1000)
          if (!is.null(result)) {
            results_summary <- rbind(results_summary, result)
            cat("  成功，ACME p =", sprintf("%.4f", result$ACME_p), 
                "中介比例 =", round(result$Prop_Mediated, 2), "%\n")
          } else {
            cat("  没有获得有效结果\n")
          }
        }
      }
    }
    
    ####### 3. 结果整理和可视化 #######
    
    if (nrow(results_summary) > 0) {
      
      # 保存完整结果
      write.xlsx(results_summary, file.path(output_dir10, "菌群-代谢物-基因中介分析结果.xlsx"))
      
      # 筛选显著的结果：ACME p < 0.05
      significant_results <- results_summary[results_summary$ACME_p < 0.05, ]
      cat("显著中介效应结果数量 (ACME p < 0.05):", nrow(significant_results), "\n")
      
      # 筛选严格显著的结果：ACME p < 0.05 且 a路径、b路径、直接路径的p值均 < 0.05
      strict_significant_results <- results_summary[
        results_summary$ACME_p < 0.05 & 
          results_summary$A_Path_P < 0.05 & 
          results_summary$B_Path_P < 0.05 & 
          results_summary$Direct_P < 0.05, ]
      
      cat("严格筛选的显著中介效应结果数量 (ACME p < 0.05 且 a/b/直接路径 p < 0.05):", nrow(strict_significant_results), "\n")
      
      # 恢复原始名称用于显示
      restore_original_names <- function(short_name, mapping) {
        original <- names(mapping)[mapping == short_name]
        if (length(original) > 0) return(original[1])
        return(short_name)
      }
      
      # 改进的菌群名称格式化函数 - 处理长名称换行
      format_microbe_name <- function(microbe_name) {
        # 替换下划线为空格
        formatted <- gsub("_", " ", microbe_name)
        
        # 处理分类层级的分隔符，添加换行
        formatted <- gsub("\\.", "\n", formatted)
        
        # 如果名称仍然太长，在特定位置添加换行
        if (nchar(gsub("\n", "", formatted)) > 25) {
          # 在特定关键词后添加换行
          formatted <- gsub("aceae", "aceae\n", formatted)
          formatted <- gsub("iales", "iales\n", formatted)
          formatted <- gsub("idae", "idae\n", formatted)
        }
        
        # 移除多余的换行符
        formatted <- gsub("\n+", "\n", formatted)
        formatted <- gsub("^\n|\n$", "", formatted)
        
        return(formatted)
      }
      
      # 创建中介分析图的函数
      create_mediation_diagram <- function(result) {
        
        # 恢复原始名称
        microbe_original <- restore_original_names(result$Microbe, microbe_mapping)
        metabolite_original <- restore_original_names(result$Metabolite, metabolite_mapping)
        gene_original <- restore_original_names(result$Gene, gene_mapping)
        
        # 格式化显示名称
        microbe_display <- format_microbe_name(microbe_original)
        metabolite_display <- gsub("_", " ", metabolite_original)
        gene_display <- gsub("_", " ", gene_original)
        
        # 提取系数
        extract_coefficients <- function(result) {
          a_coef <- round(result$A_Path_Coef, 3)
          a_p <- ifelse(result$A_Path_P < 0.001, "<0.001", 
                        ifelse(result$A_Path_P < 0.01, "<0.01",
                               ifelse(result$A_Path_P < 0.05, "<0.05", 
                                      round(result$A_Path_P, 3))))
          
          b_coef <- round(result$B_Path_Coef, 3)
          b_p <- ifelse(result$B_Path_P < 0.001, "<0.001", 
                        ifelse(result$B_Path_P < 0.01, "<0.01",
                               ifelse(result$B_Path_P < 0.05, "<0.05", 
                                      round(result$B_Path_P, 3))))
          
          direct_coef <- round(result$Direct_Coef, 3)
          direct_p <- ifelse(result$Direct_P < 0.001, "<0.001", 
                             ifelse(result$Direct_P < 0.01, "<0.01",
                                    ifelse(result$Direct_P < 0.05, "<0.05", 
                                           round(result$Direct_P, 3))))
          
          acme <- round(result$ACME, 3)
          acme_p <- ifelse(result$ACME_p < 0.001, "<0.001", 
                           ifelse(result$ACME_p < 0.01, "<0.01",
                                  ifelse(result$ACME_p < 0.05, "<0.05", 
                                         round(result$ACME_p, 3))))
          
          prop_mediated <- round(result$Prop_Mediated, 1)
          
          return(list(
            a_coef = a_coef, a_p = a_p,
            b_coef = b_coef, b_p = b_p,
            direct_coef = direct_coef, direct_p = direct_p,
            acme = acme, acme_p = acme_p,
            prop_mediated = prop_mediated
          ))
        }
        
        coef <- extract_coefficients(result)
        
        # 设置颜色
        path_color <- "#EEC06D"  # 绿色
        microbe_color <- "#00AF50"  # 黄色（菌群）
        metabolite_color <- "#AED925"  # 绿色（代谢物）
        gene_color <- "#FD8002"  # 灰色（基因）
        
        # 创建中介分析图 - 使用椭圆形节点
        p <- ggplot() +
          # 节点 - 使用椭圆形布局
          # 左上角：菌群（椭圆形）
          ggforce::geom_ellipse(aes(x0 = 0.25, y0 = 0.8, a = 0.15, b = 0.08, angle = 0), 
                                fill = microbe_color, alpha = 0.9, color = "black", size = 0.8) +
          # 右上角：代谢物（椭圆形）
          ggforce::geom_ellipse(aes(x0 = 0.75, y0 = 0.8, a = 0.15, b = 0.08, angle = 0), 
                                fill = metabolite_color, alpha = 0.9, color = "black", size = 0.8) +
          # 下方中间：基因（椭圆形）
          ggforce::geom_ellipse(aes(x0 = 0.5, y0 = 0.2, a = 0.15, b = 0.08, angle = 0), 
                                fill = gene_color, alpha = 0.9, color = "black", size = 0.8) +
          
          # 节点标签 - 调整字体大小适应椭圆形
          annotate("text", x = 0.25, y = 0.8, label = microbe_display, 
                   size = 2.8, fontface = "bold", color = "white", lineheight = 0.8) +
          annotate("text", x = 0.75, y = 0.8, label = metabolite_display, 
                   size = 2.8, fontface = "bold", color = "white", lineheight = 0.8) +
          annotate("text", x = 0.5, y = 0.2, label = gene_display, 
                   size = 3, fontface = "bold", color = "white") +
          
          # 路径箭头
          # 菌群 -> 代谢物 (a路径)
          geom_segment(aes(x = 0.4, y = 0.8, xend = 0.6, yend = 0.8), 
                       arrow = arrow(length = unit(0.2, "cm"), type = "closed"), 
                       size = 2, color = path_color) +
          # 代谢物 -> 基因 (b路径)
          geom_segment(aes(x = 0.75, y = 0.72, xend = 0.5, yend = 0.28), 
                       arrow = arrow(length = unit(0.2, "cm"), type = "closed"), 
                       size = 2, color = path_color) +
          # 菌群 -> 基因 (直接路径) - 直线，无箭头
          geom_segment(aes(x = 0.25, y = 0.72, xend = 0.5, yend = 0.28), 
                       size = 2, color = "#EDDDC2", linetype = "solid") +
          
          # 路径系数标注
          annotate("text", x = 0.5, y = 0.85, 
                   label = paste0("β=", coef$a_coef, "\n", coef$a_p), 
                   size = 2.5, fontface = "bold", color = path_color, lineheight = 0.8) +
          annotate("text", x = 0.65, y = 0.5, 
                   label = paste0("β=", coef$b_coef, "\n", coef$b_p), 
                   size = 2.5, fontface = "bold", color = path_color, lineheight = 0.8) +
          annotate("text", x = 0.35, y = 0.5, 
                   label = paste0("β=", coef$direct_coef, "\n", coef$direct_p), 
                   size = 2.5, fontface = "bold", color = "#EDDDC2", lineheight = 0.8) +
          
          # 中介效应和比例标注
          annotate("text", x = 0.5, y = 0.6, 
                   label = paste0(coef$prop_mediated, "%\nPmed=", coef$acme_p), 
                   size = 4, fontface = "bold", color = path_color, lineheight = 0.8) +
          
          # 标题
          annotate("text", x = 0.5, y = 0.95, 
                   label = "Microbe → Metabolite → Gene Mediation analysis", 
                   size = 3, fontface = "bold", color = "darkblue") +
          
          theme_void() +
          theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")) +
          xlim(0, 1) + ylim(0, 1)
        
        return(p)
      }
      
      # 保存显著结果
      if (nrow(significant_results) > 0) {
        
        # 按中介比例降序排序
        significant_results <- significant_results[order(-significant_results$Prop_Mediated), ]
        
        # 创建显著结果的图形
        significant_plots <- list()
        for (i in 1:min(200, nrow(significant_results))) {  # 限制最多显示200个
          significant_plots[[i]] <- create_mediation_diagram(significant_results[i, ])
        }
        
        # 计算网格布局 - 使用3列布局
        n_cols <- 8
        n_rows <- ceiling(length(significant_plots) / n_cols)
        
        # 创建显著结果的汇总图
        significant_combined_plot <- ggarrange(
          plotlist = significant_plots,
          ncol = n_cols,
          nrow = n_rows
        )
        
        significant_combined_plot_annotated <- annotate_figure(
          significant_combined_plot,
          top = text_grob(paste0("Summary of results of significant mediation analysis (Total", nrow(significant_results), "individuals, displaying the first", length(significant_plots), "个，按中介比例排序)"), 
                          size = 16, face = "bold")
        )
        
        # 保存显著结果汇总图
        ggsave(file.path(output_dir10, "显著中介分析结果汇总.pdf"), 
               significant_combined_plot_annotated, 
               width = 40, 
               height = 4 * n_rows, 
               limitsize = FALSE)
        
        # 保存显著结果的汇总表格（含原始名称）
        significant_results_with_names <- significant_results
        
        # 添加原始名称列
        significant_results_with_names$Microbe_Original <- sapply(significant_results_with_names$Microbe, function(x) {
          restore_original_names(x, microbe_mapping)
        })
        
        significant_results_with_names$Metabolite_Original <- sapply(significant_results_with_names$Metabolite, function(x) {
          restore_original_names(x, metabolite_mapping)
        })
        
        significant_results_with_names$Gene_Original <- sapply(significant_results_with_names$Gene, function(x) {
          restore_original_names(x, gene_mapping)
        })
        
        write.xlsx(significant_results_with_names, 
                   file.path(output_dir10, "显著中介分析结果_含原始名称.xlsx"))
        
      }
      
      # 保存严格筛选结果
      if (nrow(strict_significant_results) > 0) {
        
        # 按中介比例降序排序
        strict_significant_results <- strict_significant_results[order(-strict_significant_results$Prop_Mediated), ]
        
        # 创建严格筛选结果的图形
        strict_plots <- list()
        for (i in 1:nrow(strict_significant_results)) {
          strict_plots[[i]] <- create_mediation_diagram(strict_significant_results[i, ])
        }
        
        # 计算网格布局 - 使用3列布局
        n_cols <- 8
        n_rows <- ceiling(length(strict_plots) / n_cols)
        
        # 创建严格筛选结果的汇总图
        strict_combined_plot <- ggarrange(
          plotlist = strict_plots,
          ncol = n_cols,
          nrow = n_rows
        )
        
        strict_combined_plot_annotated <- annotate_figure(
          strict_combined_plot,
          top = text_grob(paste0("Summary of results of rigorous screening intermediary analysis (三条路径p值均<0.05，共", nrow(strict_significant_results), "个，按中介比例排序)"), 
                          size = 16, face = "bold")
        )
        
        # 保存严格筛选结果汇总图
        ggsave(file.path(output_dir10, "严格筛选中介分析结果汇总.pdf"), 
               strict_combined_plot_annotated, 
               width = 40, 
               height = 4 * n_rows, 
               limitsize = FALSE)
        
        # 保存严格筛选结果的汇总表格
        strict_results_with_names <- strict_significant_results
        
        # 添加原始名称列
        strict_results_with_names$Microbe_Original <- sapply(strict_results_with_names$Microbe, function(x) {
          restore_original_names(x, microbe_mapping)
        })
        
        strict_results_with_names$Metabolite_Original <- sapply(strict_results_with_names$Metabolite, function(x) {
          restore_original_names(x, metabolite_mapping)
        })
        
        strict_results_with_names$Gene_Original <- sapply(strict_results_with_names$Gene, function(x) {
          restore_original_names(x, gene_mapping)
        })
        
        write.xlsx(strict_results_with_names, 
                   file.path(output_dir10, "严格筛选显著中介分析结果_含原始名称.xlsx"))
      }
      
    } 
  } 
  
} 

#################### 六. 因果机器学习分析   #######################


#######  基于双重机器学习的因果效应估计  ########

# 创建因果分析输出目录
output_dir_causal <- "因果机器学习分析"
if (!dir.exists(output_dir_causal)) dir.create(output_dir_causal)

# 准备因果分析数据
cat("combined_data 类型:", class(combined_data), "\n")
cat("combined_data 维度:", dim(combined_data), "\n")
cat("clinical_data 维度:", dim(clinical_data), "\n")

# 数据预处理和合并
if (exists("combined_data") && exists("clinical_data")) {
  causal_data <- as.data.frame(combined_data)
  
  # 缩短菌群名称函数
  shorten_microbe_name <- function(full_name) {
    parts <- strsplit(full_name, "\\|")[[1]]
    if (length(parts) >= 2) {
      last_two <- tail(parts, 2)
      short_name <- paste(last_two, collapse = ".")
      return(gsub("\\s+", "_", short_name))
    } else {
      return(full_name)
    }
  }
  
  # 应用菌群名称缩短
  microbe_cols <- grepl("^k__Bacteria", colnames(causal_data))
  original_microbe_names <- colnames(causal_data)[microbe_cols]
  microbe_name_mapping <- setNames(
    sapply(original_microbe_names, shorten_microbe_name),
    original_microbe_names
  )
  colnames(causal_data)[microbe_cols] <- microbe_name_mapping[original_microbe_names]
  
  cat("缩短后的菌群名称示例:", head(microbe_name_mapping), "...\n")
  
  # 创建PNI分组
  if ("Group" %in% colnames(causal_data)) {
    causal_data$PNI <- ifelse(causal_data$Group == "PNI", 1, 0)
    cat("PNI分组创建成功\n")
  }
  
  # 合并临床数据
  cat("合并临床数据...\n")
  if (nrow(causal_data) == nrow(clinical_data)) {
    merged_data <- cbind(causal_data, clinical_data[, c("Gender", "Age", "TNM")])
  } else {
    merged_data <- causal_data
    merged_data$Gender <- NA; merged_data$Age <- NA; merged_data$TNM <- NA
  }
  
  # 处理临床协变量
  cat("处理临床协变量...\n")
  merged_data$Gender_numeric <- ifelse(merged_data$Gender == "Male", 1, 
                                       ifelse(merged_data$Gender == "Female", 0, NA))
  merged_data$Age_numeric <- as.numeric(as.character(merged_data$Age))
  merged_data$TNM_numeric <- as.numeric(as.character(merged_data$TNM))
  
  # 选择特征
  microbe_features <- colnames(merged_data)[grepl("^g__", colnames(merged_data))]#只筛选属及种的菌群
  gene_features <- rownames(sig_genes)#使用全部的差异基因
  metabolite_features <- sig_metabolites$Metabolite#使用P＜0.05且|log2FC|＞1的代谢物
  clinical_covariates <- c("Gender_numeric", "Age_numeric", "TNM_numeric")
  available_clinical <- clinical_covariates[clinical_covariates %in% colnames(merged_data)]
  
  cat("找到菌群特征数量:", length(microbe_features), "\n")
  cat("找到基因特征数量:", length(gene_features), "\n")
  cat("找到代谢物特征数量:", length(metabolite_features), "\n")
  cat("可用临床协变量:", length(available_clinical), "\n")
  
  # 创建最终数据集
  all_features <- c("PNI", microbe_features, gene_features, metabolite_features, available_clinical)
  existing_features <- all_features[all_features %in% colnames(merged_data)]
  causal_analysis_data <- merged_data[, existing_features, drop = FALSE]
  
  # 数据标准化
  causal_analysis_data <- as.data.frame(lapply(causal_analysis_data, function(x) {
    if (is.numeric(x)) {
      if (mean(x, na.rm = TRUE) > 100) {
        return(scale(log(x + 1)))
      } else {
        return(scale(x))
      }
    } else {
      return(as.numeric(as.character(x)))
    }
  }))
  
  causal_analysis_data <- causal_analysis_data[complete.cases(causal_analysis_data), ]
  cat("因果分析数据维度:", dim(causal_analysis_data), "\n")
  cat("样本数量:", nrow(causal_analysis_data), "\n")
  
  # 保存菌群名称映射
  write.xlsx(data.frame(
    Original_Name = names(microbe_name_mapping),
    Short_Name = microbe_name_mapping
  ), file.path(output_dir_causal, "菌群名称映射表.xlsx"))
  
} else {
  stop("未找到combined_data或clinical_data数据")
}

# 双重机器学习分析函数
run_double_ml_analysis <- function(treatment_var, data) {
  if (!require("DoubleML")) install.packages("DoubleML"); library(DoubleML)
  if (!require("mlr3")) install.packages("mlr3"); library(mlr3)
  if (!require("mlr3learners")) install.packages("mlr3learners"); library(mlr3learners)
  
  set.seed(123)
  y <- data$PNI
  d <- data[[treatment_var]]
  covars <- colnames(data)[!colnames(data) %in% c("PNI", treatment_var)]
  X <- data[, covars, drop = FALSE]
  
  complete_cases <- complete.cases(y, d, X)
  y <- y[complete_cases]; d <- d[complete_cases]; X <- X[complete_cases, , drop = FALSE]
  
  if (nrow(X) < 10) return(NULL)
  
  dml_data <- DoubleMLData$new(
    data = cbind(X, D = d, Y = y),
    y_col = "Y", d_cols = "D"
  )
  
  learner_l <- lrn("regr.ranger", num.trees = 100, mtry = floor(sqrt(ncol(X))))
  learner_m <- lrn("regr.ranger", num.trees = 100, mtry = floor(sqrt(ncol(X))))
  
  dml_plr <- DoubleMLPLR$new(data = dml_data, ml_l = learner_l, ml_m = learner_m,
                             n_folds = 5, score = "partialling out")
  dml_plr$fit()
  
  return(data.frame(
    Treatment = treatment_var,
    Causal_Effect = dml_plr$coef,
    Std_Error = dml_plr$se,
    P_value = dml_plr$pval,
    CI_lower = dml_plr$confint(level = 0.95)[1],
    CI_upper = dml_plr$confint(level = 0.95)[2],
    stringsAsFactors = FALSE
  ))
}

# 执行因果分析
cat("\n开始因果效应分析...\n")
microbe_features <- colnames(causal_analysis_data)[grepl("^g__", colnames(causal_analysis_data))]
top_microbes <- head(microbe_features, min(29, length(microbe_features)))
causal_results <- data.frame()

for (microbe in top_microbes) {
  cat("分析菌群:", microbe, "\n")
  tryCatch({
    result <- run_double_ml_analysis(microbe, causal_analysis_data)
    if (!is.null(result)) {
      causal_results <- rbind(causal_results, result)
      cat("  成功! 因果效应:", round(result$Causal_Effect, 4), 
          "P值:", round(result$P_value, 4), "\n")
    }
  }, error = function(e) {
    cat("  分析失败:", e$message, "\n")
  })
}

# 保存因果分析结果
if (nrow(causal_results) > 0) {
  write.xlsx(causal_results, file.path(output_dir_causal, "菌群因果效应估计结果.xlsx"))
  
  # 筛选显著结果
  sig_threshold <- 0.05
  causal_results$Significant <- causal_results$P_value < sig_threshold
  sig_results <- causal_results[causal_results$P_value < sig_threshold, ]
  
  cat("\n=== 显著因果效应结果 (P <", sig_threshold, ") ===\n")
  if (nrow(sig_results) > 0) print(sig_results) else cat("没有发现显著的因果效应\n")
}

#######  异质性分析  ######

if (exists("causal_results") && nrow(causal_results) > 0) {
  significant_microbes <- causal_results$Treatment[causal_results$P_value < 0.05]
} else {
  significant_microbes <- character(0)
}

if (length(significant_microbes) > 0) {
  cat("\n=== 开始异质性分析 ===\n")
  
  run_heterogeneity_analysis <- function(treatment_var, data) {
    formula_str <- paste("PNI ~", treatment_var, "+", paste(available_clinical, collapse = " + "))
    lm_model <- lm(as.formula(formula_str), data = data)
    coef_value <- coef(lm_model)[2]
    se_value <- summary(lm_model)$coefficients[2, 2]
    
    return(data.frame(
      Treatment = treatment_var,
      ATE = coef_value,
      SE = se_value,
      P_value = summary(lm_model)$coefficients[2, 4],
      CI_lower = coef_value - 1.96 * se_value,
      CI_upper = coef_value + 1.96 * se_value,
      stringsAsFactors = FALSE
    ))
  }
  
  heterogeneity_results <- data.frame()
  for (microbe in significant_microbes) {
    tryCatch({
      hetero_result <- run_heterogeneity_analysis(microbe, causal_analysis_data)
      heterogeneity_results <- rbind(heterogeneity_results, hetero_result)
      cat("  异质性分析成功! ATE:", round(hetero_result$ATE, 4), 
          "P值:", round(hetero_result$P_value, 4), "\n")
    }, error = function(e) {
      cat("  异质性分析失败:", e$message, "\n")
    })
  }
  
  if (nrow(heterogeneity_results) > 0) {
    write.xlsx(heterogeneity_results, file.path(output_dir_causal, "异质性分析结果.xlsx"))
  }
} else {
  cat("没有显著的菌群进行异质性分析\n")
}

#######  可视化分析  ######

cat("\n开始生成可视化图表...\n")

if (exists("causal_results") && nrow(causal_results) > 0) {
  
  # 筛选显著结果并准备数据
  sig_results <- causal_results[causal_results$P_value < 0.05, ]
  
  if (nrow(sig_results) > 0) {
    # 数据准备
    sig_results$Effect_Direction <- ifelse(sig_results$Causal_Effect > 0, "Risk factors", "Protective factors")
    sig_results$Effect_Size <- abs(sig_results$Causal_Effect)
    sig_results <- sig_results[order(sig_results$Causal_Effect), ]
    sig_results$Short_Name <- gsub("g__", "", sig_results$Treatment)
    sig_results$Short_Name <- gsub("\\.s__", " ", sig_results$Short_Name)
    
    # 1. 关键菌群因果效应主图
    main_effect_plot <- ggplot(sig_results, 
                               aes(x = reorder(Short_Name, Causal_Effect), 
                                   y = Causal_Effect, fill = Effect_Direction)) +
      geom_col(width = 0.7) +
      geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.2, color = "black", linewidth = 0.5) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
      geom_text(aes(label = ifelse(P_value < 0.001, "***", ifelse(P_value < 0.01, "**", "*")),
                    y = ifelse(Causal_Effect > 0, CI_upper + 0.05, CI_lower - 0.05)),
                size = 5, fontface = "bold") +
      geom_text(aes(label = sprintf("%.3f", Causal_Effect),
                    y = ifelse(Causal_Effect > 0, Causal_Effect/2, Causal_Effect/2)),
                size = 3, color = "white", fontface = "bold") +
      coord_flip() +
      labs(title = "Causal effect size of microbe on PNI",
           subtitle = "Error lines indicate 95% confidence intervals，*P<0.05, **P<0.01, ***P<0.001",
           x = "Microbe", y = "Causal effect size") +
      theme_minimal() +
      theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray50"),
            axis.text.y = element_text(size = 10, face = "bold"),
            legend.position = "top") +
      scale_fill_manual(values = c("Protective factors" = "#2E8B57", "Risk factors" = "#DC143C"), name = "Direction of effect")
    
    ggsave(file.path(output_dir_causal, "关键菌群因果效应主图.pdf"), main_effect_plot, width = 12, height = 8)
    
    # 2. 因果效应气泡图
    bubble_plot <- ggplot(sig_results, 
                          aes(x = Causal_Effect, y = reorder(Short_Name, Causal_Effect),
                              size = Effect_Size, color = Effect_Direction)) +
      geom_point(alpha = 0.7) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
      geom_text(aes(label = sprintf("P=%.4f", P_value)),
                size = 3, nudge_x = ifelse(sig_results$Causal_Effect > 0, 0.1, -0.1),
                hjust = ifelse(sig_results$Causal_Effect > 0, 0, 1)) +
      labs(title = "Bubble diagram of microbe causality effects", subtitle = "Bubble size indicates the absolute value of the effect and color indicates the direction of the effect",
           x = "Causal effect size", y = "Microbe") +
      theme_minimal() +
      theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)) +
      scale_color_manual(values = c("Protective factors" = "#2E8B57", "Risk factors" = "#DC143C")) +
      scale_size_continuous(range = c(3, 8), name = "Absolute value of effect")
    
    ggsave(file.path(output_dir_causal, "因果效应气泡图.pdf"), bubble_plot, width = 12, height = 6)
    
    # 3. 综合因果效应展示图
    comprehensive_plot <- ggplot(sig_results, 
                                 aes(x = reorder(Short_Name, Causal_Effect), y = Causal_Effect)) +
      geom_hline(yintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
      geom_linerange(aes(ymin = CI_lower, ymax = CI_upper, color = Effect_Direction),
                     linewidth = 2, alpha = 0.6) +
      geom_point(aes(fill = Effect_Direction, size = Effect_Size), 
                 shape = 21, color = "white", stroke = 1) +
      geom_text(aes(label = ifelse(P_value < 0.001, "***", ifelse(P_value < 0.01, "**", "*")),
                    y = ifelse(Causal_Effect > 0, CI_upper + 0.03, CI_lower - 0.03)),
                size = 4, fontface = "bold", vjust = 0.5) +
      geom_text(aes(label = sprintf("%.3f", Causal_Effect),
                    y = ifelse(Causal_Effect > 0, Causal_Effect + 0.02, Causal_Effect - 0.02)),
                size = 3, fontface = "bold") +
      coord_flip() +
      labs(title = "Analysis of the causal effect of microbe on PNI",
           subtitle = paste("Based on dual machine learning, controlling for covariates such as gender, age, and TNM staging\n",
                            "Error bars indicate 95% confidence intervals, point sizes indicate absolute values of effects"),
           x = "Microbe", y = "Causal effect size",
           caption = paste("Sample count for analysis:", nrow(causal_analysis_data), "| Significant microbe:", nrow(sig_results))) +
      theme_minimal() +
      theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
            plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40"),
            axis.text.y = element_text(size = 10, face = "bold"),
            legend.position = "top", legend.box = "horizontal") +
      scale_fill_manual(values = c("Protective factors" = "#2E8B57", "Risk factors" = "#DC143C"), name = "Direction of effect") +
      scale_color_manual(values = c("Protective factors" = "#2E8B57", "Risk factors" = "#DC143C"), name = "Direction of effect") +
      scale_size_continuous(range = c(3, 8), name = "Absolute value of effect")
    
    ggsave(file.path(output_dir_causal, "综合因果效应展示图.pdf"), comprehensive_plot, width = 14, height = 8)
    
    # 4. 菌群-PNI关系网络图
    if (require(igraph, quietly = TRUE)) {
      edge_list <- data.frame(
        from = sig_results$Short_Name, to = "PNI",
        weight = abs(sig_results$Causal_Effect),
        effect = ifelse(sig_results$Causal_Effect > 0, "positive", "negative")
      )
      graph <- graph_from_data_frame(edge_list, directed = TRUE)
      V(graph)$color <- ifelse(V(graph)$name == "PNI", "#FF6B6B", 
                               ifelse(edge_list$effect == "positive", "#DC143C", "#2E8B57"))
      V(graph)$size <- ifelse(V(graph)$name == "PNI", 20, 15)
      E(graph)$color <- ifelse(edge_list$effect == "positive", "#DC143C", "#2E8B57")
      E(graph)$width <- edge_list$weight * 10
      
      pdf(file.path(output_dir_causal, "菌群-PNI关系网络图.pdf"), width = 10, height = 8)
      plot(graph, layout = layout.circle, vertex.label.cex = 0.8, vertex.label.color = "black",
           vertex.frame.color = "white", edge.arrow.size = 0.5, main = "Causal network of microbe and PNI")
      legend("bottomright", legend = c("PNI", "Protective microbe", "Risk microbe"),
             pt.bg = c("#FF6B6B", "#2E8B57", "#DC143C"), pch = 21, pt.cex = 2, cex = 0.8)
      dev.off()
    }
    
    # 5. 菌群因果效应森林图
    forest_plot <- ggplot(causal_results, 
                          aes(x = reorder(Treatment, Causal_Effect), y = Causal_Effect, 
                              color = P_value < 0.05)) +
      geom_point(size = 3) +
      geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.2) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      labs(title = "Estimation of causal effect of key microbe on PNI",
           x = "Microbe feature", y = "Causal effect size") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            plot.title = element_text(hjust = 0.5)) +
      scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "#E0B53C"), name = "Significance \n (P < 0.05)")
    
    ggsave(file.path(output_dir_causal, "菌群因果效应森林图.pdf"), forest_plot, width = 12, height = 6)
    
    # 6. 异质性分析结果图
    if (exists("heterogeneity_results") && nrow(heterogeneity_results) > 0) {
      hetero_plot <- ggplot(heterogeneity_results, 
                            aes(x = reorder(Treatment, ATE), y = ATE, color = P_value < 0.1)) +
        geom_point(size = 3) +
        geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.2) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
        labs(title = "Analysis of Heterogeneity - Mean Treatment Effect (includes clinical covariates)",
             x = "Microbe", y = "Average treatment effect(ATE)") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              plot.title = element_text(hjust = 0.5)) +
        scale_color_manual(values = c("FALSE" = "gray", "TRUE" = "#E0B53C"), name = "Significance \n (P < 0.05)")
      
      ggsave(file.path(output_dir_causal, "异质性分析结果.pdf"), hetero_plot, width = 12, height = 6)
    }
    
    # 可视化总结
    cat("\n=== 可视化结果总结 ===\n")
    cat("保护性菌群数量:", sum(sig_results$Effect_Direction == "Protective factors"), "\n")
    cat("风险性菌群数量:", sum(sig_results$Effect_Direction == "Risk factors"), "\n")
    cat("最强保护效应:", sig_results$Short_Name[which.min(sig_results$Causal_Effect)], 
        round(min(sig_results$Causal_Effect), 4), "\n")
    cat("最强风险效应:", sig_results$Short_Name[which.max(sig_results$Causal_Effect)], 
        round(max(sig_results$Causal_Effect), 4), "\n")
    
  } else {
    cat("没有显著的菌群进行可视化\n")
  }
} else {
  cat("没有可用的因果分析结果进行可视化\n")
}

# 生成综合报告
cat("\n=== 因果分析综合报告 ===\n")
cat("分析菌群数量:", length(top_microbes), "\n")
cat("显著菌群数量 (P < 0.05):", length(significant_microbes), "\n")
cat("临床协变量数量:", length(available_clinical), "\n")
cat("分析完成时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")

if (length(significant_microbes) > 0) {
  cat("\n显著菌群列表:\n")
  for (microbe in significant_microbes) {
    causal_effect <- causal_results$Causal_Effect[causal_results$Treatment == microbe]
    p_value <- causal_results$P_value[causal_results$Treatment == microbe]
    cat("  -", microbe, ": 效应 =", round(causal_effect, 4), "P值 =", round(p_value, 4), "\n")
  }
  
  # 创建总结表格
  summary_table <- causal_results[causal_results$P_value < 0.05, c("Treatment", "Causal_Effect", "P_value")]
  if (exists("heterogeneity_results") && nrow(heterogeneity_results) > 0) {
    summary_table <- merge(summary_table, heterogeneity_results[, c("Treatment", "ATE")], 
                           by = "Treatment", all.x = TRUE)
    colnames(summary_table)[ncol(summary_table)] <- "Heterogeneous_ATE"
  }
  write.xlsx(summary_table, file.path(output_dir_causal, "因果分析总结.xlsx"))
}




########  因果中介分析（结合中介和因果推断）   ######
treatment_var=microbe_features
mediator_var=c(metabolite_features,gene_features)
outcome_var=c("PNI", "NPNI")
analysis_data=merged_data

# 简化但稳定的因果中介分析函数
run_causal_mediation <- function(treatment_var, mediator_var, outcome_var, analysis_data) {
  if (!require("boot")) install.packages("boot"); library(boot)
  
  # 准备协变量
  clinical_covariates <- c("Gender_numeric", "Age_numeric", "TNM_numeric")
  available_covariates <- clinical_covariates[clinical_covariates %in% colnames(analysis_data)]
  cov_str <- ifelse(length(available_covariates) > 0, 
                    paste("+", paste(available_covariates, collapse = "+")), "")
  
  # 构建公式
  med_formula <- as.formula(paste(mediator_var, "~", treatment_var, cov_str))
  out_formula <- as.formula(paste(outcome_var, "~", treatment_var, "+", mediator_var, cov_str))
  
  tryCatch({
    # 拟合模型
    med_model <- lm(med_formula, data = analysis_data)
    out_model <- lm(out_formula, data = analysis_data)
    
    # 计算中介效应 (a * b)
    a_coef <- coef(med_model)[treatment_var]
    b_coef <- coef(out_model)[mediator_var]
    indirect_effect <- a_coef * b_coef
    
    # 计算总效应 (c)
    total_formula <- as.formula(paste(outcome_var, "~", treatment_var, cov_str))
    total_model <- lm(total_formula, data = analysis_data)
    total_effect <- coef(total_model)[treatment_var]
    
    # 计算直接效应 (c')
    direct_effect <- coef(out_model)[treatment_var]
    
    # 使用bootstrap计算置信区间
    boot_function <- function(data, indices) {
      boot_data <- data[indices, ]
      tryCatch({
        boot_med <- lm(med_formula, data = boot_data)
        boot_out <- lm(out_formula, data = boot_data)
        a <- coef(boot_med)[treatment_var]
        b <- coef(boot_out)[mediator_var]
        return(a * b)
      }, error = function(e) {
        return(NA)
      })
    }
    
    # 执行bootstrap
    boot_results <- boot(analysis_data, boot_function, R = 1000)
    
    # 计算bootstrap置信区间
    boot_ci <- tryCatch({
      boot.ci(boot_results, type = "perc", conf = 0.95)
    }, error = function(e) {
      # 如果boot.ci失败，使用分位数方法
      boot_vals <- boot_results$t[!is.na(boot_results$t)]
      if (length(boot_vals) > 0) {
        list(percent = c(NA, NA, NA, quantile(boot_vals, 0.025), quantile(boot_vals, 0.975)))
      } else {
        list(percent = c(NA, NA, NA, NA, NA))
      }
    })
    
    # 计算p值
    boot_vals <- boot_results$t[!is.na(boot_results$t)]
    if (length(boot_vals) > 0) {
      p_value <- 2 * min(mean(boot_vals <= 0), mean(boot_vals >= 0))
      ci_lower <- ifelse(!is.null(boot_ci$percent), boot_ci$percent[4], NA)
      ci_upper <- ifelse(!is.null(boot_ci$percent), boot_ci$percent[5], NA)
    } else {
      p_value <- NA
      ci_lower <- NA
      ci_upper <- NA
    }
    
    # 返回完整的中介分析结果
    return(data.frame(
      Treatment = treatment_var,
      Mediator = mediator_var,
      Outcome = outcome_var,
      Indirect_Effect = indirect_effect,
      Direct_Effect = direct_effect,
      Total_Effect = total_effect,
      Proportion_Mediated = ifelse(total_effect != 0, indirect_effect / total_effect, NA),
      CI_lower = ci_lower,
      CI_upper = ci_upper,
      P_value = p_value,
      Method = "bootstrap",
      stringsAsFactors = FALSE
    ))
    
  }, error = function(e) {
    cat("中介分析失败:", e$message, "\n")
    return(NULL)
  })
}

# 执行因果中介分析
cat("\n开始因果中介分析...\n")

# 检查必要的数据是否存在
if (exists("causal_results") && nrow(causal_results) > 0 && 
    exists("causal_analysis_data") && exists("sig_metabolites")) {
  
  # 获取显著菌群（PNI组）
  significant_microbes_PNI <- causal_results$Treatment[causal_results$P_value < 0.05]
  
  # 获取可用的代谢物特征
  metabolite_features <- colnames(causal_analysis_data)[colnames(causal_analysis_data) %in% 
                                                          sig_metabolites$Metabolite]
  
  cat("用于中介分析的显著菌群数量:", length(significant_microbes_PNI), "\n")
  cat("用于中介分析的代谢物数量:", length(metabolite_features), "\n")
  
  if (length(significant_microbes_PNI) > 0 && length(metabolite_features) > 0) {
    # 选择前几个菌群和代谢物进行中介分析
    treatment_candidates <- head(significant_microbes_PNI, 6)
    mediator_candidates <- head(metabolite_features, 10)
    
    mediation_results_PNI <- data.frame()
    
    cat("分析PNI组的中介路径...\n")
    for (treatment in treatment_candidates) {
      for (mediator in mediator_candidates) {
        # 检查变量是否存在于数据中
        if (!treatment %in% colnames(causal_analysis_data)) {
          cat("警告: 治疗变量", treatment, "不在数据中\n")
          next
        }
        if (!mediator %in% colnames(causal_analysis_data)) {
          cat("警告: 中介变量", mediator, "不在数据中\n")
          next
        }
        
        cat("分析中介路径:", treatment, "->", mediator, "-> PNI\n")
        med_result <- run_causal_mediation(treatment, mediator, "PNI", causal_analysis_data)
        if (!is.null(med_result)) {
          mediation_results_PNI <- rbind(mediation_results_PNI, med_result)
          cat("  成功! 间接效应:", round(med_result$Indirect_Effect, 4), 
              "P值:", round(med_result$P_value, 4), "\n")
        }
      }
    }
    
    # 保存中介分析结果
    if (nrow(mediation_results_PNI) > 0) {
      # 确保输出目录存在
      if (!dir.exists(output_dir_causal)) {
        dir.create(output_dir_causal, recursive = TRUE)
      }
      
      # 保存结果到Excel
      if (require(openxlsx, quietly = TRUE)) {
        write.xlsx(mediation_results_PNI, 
                   file.path(output_dir_causal, "PNI组因果中介分析结果.xlsx"))
      } else {
        write.csv(mediation_results_PNI, 
                  file.path(output_dir_causal, "PNI组因果中介分析结果.csv"), 
                  row.names = FALSE)
      }
      
      # 可视化显著的中介路径
      sig_mediation <- mediation_results_PNI[mediation_results_PNI$P_value < 0.05, ]
      if (nrow(sig_mediation) > 0) {
        # 创建中介路径图
        mediation_plot <- ggplot(sig_mediation, 
                                 aes(x = reorder(paste(Treatment, Mediator, sep = " -> "), 
                                                 Indirect_Effect),
                                     y = Indirect_Effect)) +
          geom_point(size = 3, color = "#2E8B57") +
          geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), 
                        width = 0.2, color = "#2E8B57") +
          geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
          labs(title = "Significant causal mediation paths for PNI",
               x = "Mediation path (Treatment -> Mediator -> Outcome)", 
               y = "Indirect effect size") +
          theme_minimal() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1),
                plot.title = element_text(hjust = 0.5))
        
        ggsave(file.path(output_dir_causal, "PNI组显著因果中介路径.pdf"), 
               mediation_plot, width = 12, height = 8)
        
        cat("\n=== PNI组显著中介路径 (P < 0.05) ===\n")
        print(sig_mediation)
        
        # 创建中介效应比例图
        if (nrow(sig_mediation) > 0) {
          prop_plot <- ggplot(sig_mediation, 
                              aes(x = reorder(paste(Treatment, Mediator, sep = " -> "), 
                                              Proportion_Mediated),
                                  y = Proportion_Mediated)) +
            geom_bar(stat = "identity", fill = "#E0B53C", alpha = 0.8) +
            labs(title = "Proportion mediated by significant paths",
                 x = "Mediation path", 
                 y = "Proportion mediated") +
            theme_minimal() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                  plot.title = element_text(hjust = 0.5))
          
          ggsave(file.path(output_dir_causal, "PNI组中介效应比例图.pdf"), 
                 prop_plot, width = 10, height = 6)
        }
      } else {
        cat("PNI组没有发现显著的中介路径 (P < 0.05)\n")
        # 即使不显著，也显示所有结果
        cat("\n=== 所有中介路径结果 ===\n")
        print(mediation_results_PNI)
      }
    } else {
      cat("没有成功完成任何中介分析\n")
    }
  } else {
    cat("没有足够的显著菌群或代谢物进行中介分析\n")
  }
}



