# =============================================================================
# 16S rRNA 扩增子数据分析模板 —— microeco 2.x
# 说明：
#   - 默认用 microeco 内置 16S 示例数据（湿地土壤，分组列 Group），可直接跑通作演示。
#   - 处理自己的数据时，替换 "PHASE 1" 的导入部分即可（见 file2meco）。
#   - 每一阶段都先打印/保存对象，便于核对；不要跳过注释里的检查点。
#   - 运行前请确认已安装 microeco 及所需附加包（见 scripts/check_microeco_env.R）。
#   - 本模板未在无 R 环境中执行验证；如遇 API 差异以 ?类名 与 refs/microeco/R/ 为准。
# =============================================================================

suppressPackageStartupMessages({
  library(microeco)
  library(magrittr)
  library(ggplot2)
})

set.seed(123)
options(stringsAsFactors = FALSE)

out_dir <- "output"
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

# 图同时存 PDF（矢量）与 PNG（300 dpi，便于预览/汇报）
save_fig <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, "figures", paste0(name, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(out_dir, "figures", paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

# =============================================================================
# PHASE 0 —— 数据审计（换成自己的数据后，请逐项查看）
# =============================================================================
data(sample_info_16S)
data(otu_table_16S)
data(taxonomy_table_16S)
data(phylo_tree_16S)
data(env_data_16S)

cat("样本数:", nrow(sample_info_16S), "\n")
cat("特征数:", nrow(otu_table_16S), "\n")
cat("分组表:\n"); print(table(sample_info_16S$Group))
cat("测序深度范围:\n"); print(range(colSums(otu_table_16S)))
cat("样本名是否与分组表行名一致:\n")
print(setequal(colnames(otu_table_16S), rownames(sample_info_16S)))

# =============================================================================
# PHASE 1 —— 上游产物 -> microtable
#   自己的数据二选一：
#   (a) file2meco 导入，如：
#       library(file2meco)
#       mt <- qiime2meco(abund_file_path = "...", sample_table = "...",
#                        taxonomy_table = "...", phylo_tree = ..., rep_fasta = ...,
#                        auto_tidy = TRUE)
#   (b) 手工读入三个 data.frame（otu 行=特征列=样本；tax 行名=特征；
#       sample 行名=样本名），用 microtable$new() 组装。
# =============================================================================
mt <- microtable$new(
  sample_table = sample_info_16S,
  otu_table    = otu_table_16S,
  tax_table    = taxonomy_table_16S,
  phylo_tree   = phylo_tree_16S
)

# 统一分类前缀（k__/p__/c__/o__/f__/g__/s__），清理 NA/unknown
mt$tax_table %<>% tidy_taxonomy

# 去除叶绿体/线粒体等污染序列；按需扩充 taxa 向量
mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))

# 对齐所有表（过滤后必须执行）
mt$tidy_dataset()

# 过滤低丰度/低出现率特征：阈值需事先定、写进 Methods，并做敏感性检查
mt$filter_taxa(rel_abund = 0.0001, freq = 0.1)
mt$tidy_dataset()
cat("过滤后特征数:", nrow(mt$otu_table), "\n")
cat("过滤后样本深度范围:\n"); print(range(mt$sample_sums()))

saveRDS(mt, file.path(out_dir, "objects", "01_microtable_clean.rds"))

# =============================================================================
# PHASE 2 —— 标准化副本
#   2a) 用于 α/β 多样性的等深度子采样副本（深度依据深度分布/平台期/最小深度）
#   2b) 用于差异检验的原始计数副本（ANCOM-BC2/DESeq2/edgeR/ALDEx2 等不要用 rarefied）
# =============================================================================
rarefy_depth <- min(mt$sample_sums())  # 默认取过滤后的最小深度，保留全部样本；也可按深度分布/稀释曲线设为固定值，但需记录被舍弃的样本
n_before_rare <- ncol(mt$otu_table)
if (rarefy_depth < 1000) {
  warning("最小样本深度 < 1000，等深度子采样后信息量很低：先考虑过滤浅测序样本或调整特征过滤阈值")
}

mt_rare <- clone(mt)
mt_rare$rarefy_samples(sample.size = rarefy_depth, method = "rarefy")
cat("rarefy 后深度:\n"); print(range(mt_rare$sample_sums()))
cat("rarefy 保留样本数:", ncol(mt_rare$otu_table), "/", n_before_rare, "\n")

# 其他标准化（按需使用，例：TSS / CLR）
# mt_tss <- trans_norm$new(dataset = mt)$norm(method = "tss")
# mt_clr <- trans_norm$new(dataset = mt)$norm(method = "clr")
saveRDS(mt_rare, file.path(out_dir, "objects", "02_microtable_rarefied.rds"))

# =============================================================================
# PHASE 3 —— 丰度计算与组成可视化（trans_abund）
# =============================================================================
mt_rare$cal_abund()
mt_rare$save_abund(dirpath = file.path(out_dir, "tables", "taxa_abund"))

t_abund <- trans_abund$new(dataset = mt_rare, taxrank = "Phylum", ntaxa = 8)
g_abund <- t_abund$plot_bar(others_color = "grey70", xtext_keep = FALSE, legend_text_italic = FALSE)
save_fig(g_abund, "01_phylum_bar", width = 8, height = 5)

# 组均值柱 / 冲积图 / 热图（按需）
# t_abund_g <- trans_abund$new(dataset = mt_rare, taxrank = "Phylum", ntaxa = 8, groupmean = "Group")
# g_abund_g <- t_abund_g$plot_bar(others_color = "grey70", legend_text_italic = FALSE)

# =============================================================================
# PHASE 4 —— α 多样性（trans_alpha）
# =============================================================================
mt_rare$cal_alphadiv(PD = FALSE)  # PD = TRUE 需系统发育树，略慢
write.csv(mt_rare$alpha_diversity,
          file.path(out_dir, "tables", "alpha_diversity.csv"), row.names = TRUE)

t_alpha <- trans_alpha$new(dataset = mt_rare, group = "Group")
t_alpha$cal_diff(method = "KW")   # 两组可用 "wilcox"；多组事后 "KW_dunn"；参数法 "anova"
write.csv(t_alpha$res_diff,
          file.path(out_dir, "tables", "alpha_diff_KW.csv"), row.names = FALSE)

g_alpha <- t_alpha$plot_alpha(plot_type = "errorbar", measure = "Shannon", add_sig = TRUE)
save_fig(g_alpha, "02_alpha_shannon", width = 6, height = 5)

# =============================================================================
# PHASE 5 —— β 多样性（trans_beta）
# =============================================================================
mt_rare$cal_betadiv(unifrac = FALSE)   # 需要 UniFrac 时改 unifrac = TRUE（需 GUniFrac）
mt_rare$save_betadiv(dirpath = file.path(out_dir, "tables", "beta_diversity"))

t_beta <- trans_beta$new(dataset = mt_rare, group = "Group", measure = "bray")
t_beta$cal_ordination(method = "PCoA", ncomp = 5)
g_ord <- t_beta$plot_ordination(plot_color = "Group", plot_type = c("point", "ellipse"))
save_fig(g_ord, "03_pcoa_bray", width = 6.5, height = 5.5)

t_beta$cal_manova(manova_all = TRUE)
write.csv(t_beta$res_manova,
          file.path(out_dir, "tables", "permanova.csv"), row.names = FALSE)

# 离散度检验（PERMDISP）：与 PERMANOVA 一起报告
t_beta$cal_betadisper()
capture.output(t_beta$res_betadisper, file = file.path(out_dir, "tables", "betadisper.txt"))

# 组间距离比较（可选）
# t_beta$cal_group_distance(within_group = TRUE)
# t_beta$cal_group_distance_diff(method = "wilcox")
# g_gd <- t_beta$plot_group_distance()

# =============================================================================
# PHASE 6 —— 差异丰度（trans_diff）
#   建议：主方法（如 ancombc2 / MaAsLin2 / DESeq2 等）+ 原理不同的敏感性方法
#   注意：计数型方法用未 rarefied 的 mt（原始计数），并各自内部标准化
# =============================================================================
t_diff <- trans_diff$new(dataset = mt_rare, method = "lefse", group = "Group", alpha = 0.01)
write.csv(t_diff$res_diff,
          file.path(out_dir, "tables", "diff_lefse.csv"), row.names = FALSE)
g_diff <- t_diff$plot_diff_bar(threshold = 4)
save_fig(g_diff, "04_lefse_bar", width = 8, height = 6)

# 敏感性方法示例（需安装相应包；对原始计数 mt）
# t_diff_kw <- trans_diff$new(dataset = mt, method = "KW", group = "Group")
# t_diff_bc <- trans_diff$new(dataset = mt, method = "ancombc2", group = "Group")  # 需 ANCOMBC
# t_diff_ds <- trans_diff$new(dataset = mt, method = "DESeq2", group = "Group")   # 需 DESeq2

# =============================================================================
# PHASE 7 —— 环境因子关联（trans_env）
# =============================================================================
t_env <- trans_env$new(dataset = mt_rare, add_data = env_data_16S[, 4:11])
t_env$cal_ordination(method = "dbRDA", use_measure = "bray")
t_env$cal_ordination_anova()
t_env$cal_ordination_envfit()
capture.output(list(terms = t_env$res_ordination_terms,
                    axis = t_env$res_ordination_axis,
                    envfit = t_env$res_ordination_envfit),
               file = file.path(out_dir, "tables", "dbRDA_stats.txt"))
g_env <- t_env$plot_ordination(plot_color = "Group")
save_fig(g_env, "05_dbrda", width = 6.5, height = 5.5)

# 相关热图（可选）
# t_env$cal_cor(method = "spearman")
# g_cor <- t_env$plot_cor()
# ggsave(file.path(out_dir, "figures", "06_env_cor.pdf"), g_cor, width = 9, height = 7)

# =============================================================================
# PHASE 8 —— 功能预测（trans_func；仅作预测，需报告数据库版本）
# =============================================================================
t_func <- trans_func$new(mt_rare)
t_func$cal_func(prok_database = "FAPROTAX")
t_func$cal_func_FR(abundance_weighted = TRUE)
write.csv(t_func$res_func_FR,
          file.path(out_dir, "tables", "func_FR_FAPROTAX.csv"), row.names = TRUE)

# =============================================================================
# PHASE 9 —— 共现网络（trans_network；样本量足够再做）
# =============================================================================
t_net <- trans_network$new(dataset = mt_rare, cor_method = "spearman", filter_thres = 0.001)
t_net$cal_network(COR_p_thres = 0.01, COR_cut = 0.6)
t_net$cal_module()
t_net$cal_network_attr()
write.csv(t_net$res_network_attr,
          file.path(out_dir, "tables", "network_attr.csv"), row.names = TRUE)
# t_net$save_network(file.path(out_dir, "objects", "network.gexf"), format = "gexf")  # 可去 Gephi 精修
# g_net <- t_net$plot_network()

# =============================================================================
# PHASE 10 —— 机器学习（可选；需 caret / randomForest / Boruta 等）
# =============================================================================
# if (requireNamespace("caret", quietly = TRUE) &&
#     requireNamespace("randomForest", quietly = TRUE)) {
#   t_cls <- trans_classifier$new(dataset = mt, y.response = "Group", x.predictors = "Genus")
#   t_cls$cal_split(prop.train = 3/4)
#   t_cls$set_trainControl(method = "repeatedcv", number = 5, repeats = 5)
#   t_cls$cal_train(method = "rf")
#   t_cls$plot_confusionMatrix()
# }

# =============================================================================
# PHASE 11 —— 零模型 / 群落构建（可选；较慢，runs >= 500）
# =============================================================================
# t_null <- trans_nullmodel$new(mt, filter_thres = 0.0005, add_data = env_data_16S)
# t_null$cal_ses_betamntd(runs = 500, abundance.weighted = TRUE, null.model = "taxa.labels")
# t_null$cal_rcbray(runs = 500)
# t_null$cal_process(use_betamntd = TRUE)
# write.csv(t_null$res_process, file.path(out_dir, "tables", "assembly_process.csv"), row.names = FALSE)

# =============================================================================
# PHASE 12 —— 复现记录
# =============================================================================
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("完成。结果位于:", normalizePath(out_dir), "\n")
