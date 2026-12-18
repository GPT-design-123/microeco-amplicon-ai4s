# microeco 2.x 类速查表（API cheat sheet）

> 依据本地源码 `refs/microeco/R/*.R`（v2.5.1）与教程 `refs/microeco_tutorial/*.Rmd`。参数默认值以源码/`?类名` 为准；这里只列高频主力方法。
> 通用模式：`环境/分析类$new(dataset = mt, ...)` → `cal_*()` 计算（结果存入对象，如 `res_*`）→ `plot_*()` 出图（返回 ggplot 或 aplot 对象）。R6 对象复制必须 `clone(mt)`，不要 `mt2 <- mt`。

---

## 1. `microtable` —— 数据容器（地基）

```r
mt <- microtable$new(otu_table, sample_table = NULL, tax_table = NULL,
                     phylo_tree = NULL, rep_fasta = NULL, auto_tidy = FALSE)
```

| 方法 | 作用 / 关键参数 |
|---|---|
| `tidy_taxonomy()`（配合 `magrittr` 管道作用于 `tax_table`） | 统一分类前缀（`k__/p__/c__/o__/f__/g__/s__`），清理 NA/unknown |
| `filter_pollution(taxa = c("mitochondria", "chloroplast"))` | 去除细胞器/污染序列（按注释文本匹配，忽略大小写） |
| `filter_taxa(rel_abund = 0, freq = 1, include_lowest = TRUE)` | 按平均相对丰度与出现频率过滤特征 |
| `tidy_dataset()` | 对齐 otu/tax/sample/tree；**每次手动改表后都要重跑** |
| `sample_sums()` / `taxa_sums()` / `sample_names()` / `taxa_names()` | 深度与特征数检查 |
| `merge_taxa(level)` / `merge_samples(group)` | 按分类阶元合并特征 / 按分组合并样本（生成新的 microtable） |
| `cal_abund(...)` | 生成 `taxa_abund` 列表（各分类阶元丰度；`rel = TRUE` 默认相对丰度） |
| `save_abund(dirpath, merge_all, rm_un, ...)` | 导出丰度表；`merge_all = TRUE` 得 mpa/STAMP 风格表 |
| `rarefy_samples(method = c("rarefy", "SRS")[1], sample.size = NULL)` | 等深度子采样；`sample.size` 缺省取最小深度 |
| `cal_alphadiv(measures = NULL, PD = FALSE)` | 生成 `alpha_diversity`（Observed、Chao1、Shannon 等；PD 需树） |
| `cal_betadiv(method = NULL, unifrac = FALSE, binary = FALSE)` | 生成 `beta_diversity` 距离矩阵列表（Bray、Jaccard；`unifrac = TRUE` 需 GUniFrac） |
| `save_table()` / `save_alphadiv()` / `save_betadiv()` | 导出基础表/α/β 结果 |

**格式硬约束**：`otu_table` 行=特征、列=样本；`tax_table` 行名同 `otu_table` 行名；`sample_table` 行名=样本名；样本名别用纯数字；列名与行名必须能对上。

---

## 2. `trans_norm` —— 标准化/转换

```r
mt_norm <- trans_norm$new(dataset = mt)$norm(method = "TSS")
```

`method` 取值（源码 `match.arg`）：`rarefy`、`srs`、`gmpr`、`clr`、`rclr`、`css`、`tss`、`ebay`、`tmm`、`deseq2`、`rle`、`wrench`、`ast`、`total`、`max`、`frequency`、`normalize`、`range`、`rank`、`standardize`、`pa`、`chi.square`、`hellinger`、`log`、`log10`、`sqrt`。
关键参数：`sample.size`（rarefy/SRS；缺省最小深度）、`rngseed = 123`、`replace = FALSE`（2.5.0 起默认无放回）、`pseudocount = 1`（CLR）。返回同类对象（新的 microtable/data.frame）。

---

## 3. `trans_abund` —— 组成可视化

```r
t1 <- trans_abund$new(dataset = mt, taxrank = "Phylum", ntaxa = 8, groupmean = NULL)
t1$plot_bar(others_color = "grey70", facet = "Group", xtext_keep = FALSE, legend_text_italic = FALSE)
```

绘图方法：`plot_bar()`（堆叠/分组均值/冲积 `use_alluvium = TRUE`）、`plot_heatmap()`、`plot_box()`、`plot_line()`、`plot_pie()`、`plot_donut()`、`plot_radar()`、`plot_tern()`。
要点：`ntaxa` 控制展示类群数，其余归“Others”；`groupmean` 给组均值柱；`bar_full = FALSE` 可去 Others；冲积/热图/雷达等可能需 `ggalluvial`、`pheatmap`、`ggtern` 等附加包。

---

## 4. `trans_venn` —— 维恩/集合

```r
tmp <- mt$merge_samples("Group")           # 或 clone 后手动分组
t1 <- trans_venn$new(tmp, ratio = "seqratio")
t1$plot_venn(); t1$plot_bar()              # UpSet 风格请查 ?trans_venn
```

`trans_comm()` 可把集合结果转为 sample-species 表（presence/absence），再交给丰度/UPGMA 等分析。

---

## 5. `trans_alpha` —— α 多样性

```r
t1 <- trans_alpha$new(dataset = mt_rare, group = "Group")
t1$cal_diff(method = "KW")                 # 或 "KW_dunn", "wilcox", "t.test", "anova"
t1$plot_alpha(measure = "Shannon", add_sig = TRUE)
```

- `cal_diff` 结果在 `t1$res_diff`；`method = "anova"`/`"KW_dunn"` 的多重比较字母可调；多因素可用 `formula = "Group+Type"`。
- `plot_alpha` 的显著性标签来自已算好的 `res_diff`，改图不重算；可加 `add = "jitter"`、调 `y_increase` 等。
- 指数名与 `alpha_diversity` 列名一致（如 `Observed`、`Chao1`、`Shannon`）。

---

## 6. `trans_beta` —— β 多样性

```r
t1 <- trans_beta$new(dataset = mt_rare, group = "Group", measure = "bray")
t1$cal_ordination(method = "PCoA", ncomp = 5)   # PCoA/NMDS/PCA/DCA/PLS-DA/OPLS-DA
t1$plot_ordination(plot_color = "Group", plot_type = c("point", "ellipse"))
t1$cal_manova(manova_all = TRUE); t1$res_manova
t1$cal_anosim(); t1$cal_betadisper(); t1$res_betadisper
t1$cal_group_distance(within_group = TRUE)
t1$cal_group_distance_diff(method = "wilcox")
t1$plot_group_distance()
```

- `measure` 可为 `beta_diversity` 列表中的名字（`bray`、`jaccard`、`unifrac`、`wunifrac` 等）或自定义对称矩阵。
- 检验：`cal_manova()`（PERMANOVA；`by_group` 可做分组内/两两）、`cal_anosim()`、`cal_betadisper()`（PERMDISP）、`cal_group_distance_diff()`（组间距离检验）。
- 结果对象：`res_ordination`、`res_manova`、`res_anosim`、`res_betadisper`、`res_group_distance` 等。

---

## 7. `trans_diff` —— 差异丰度检验

```r
t1 <- trans_diff$new(dataset = mt, method = "lefse", group = "Group", alpha = 0.01)
t1$res_diff
t1$plot_diff_bar(threshold = 4)
t1$plot_diff_abund(use_number = 1:20)
t1$plot_diff_cladogram(...)
```

`method` 合法值（源码）：`lefse`、`rf`、`metastat`、`metagenomeSeq`、`KW`、`KW_dunn`、`wilcox`、`t.test`、`anova`、`scheirerRayHare`、`lm`、`ancombc2`、`ALDEx2_t`、`ALDEx2_kw`、`DESeq2`、`edgeR`、`linda`、`maaslin`（也接受 `maaslin2`/`maaslin3` 并映射到 `maaslin`）、`betareg`、`lme`、`glmm`、`glmm_beta`、`VIP`。
- `group`：分组列名；无 `group` 时部分方法可用 `formula`（如 anova、lm、ancombc2、linda、DESeq2、maaslin 等）。
- 阶元：对高分类阶元（如 Genus）用 `taxa_level = "Genus"` 或先把 `taxa_abund` 指定给对象；`taxa_abund` 用法见教程。
- 输出：`res_diff`（含统计量/效应量/校正 p）、`res_diff_raw`（原始返回）；可视化 `plot_diff_bar`、`plot_diff_abund`、`plot_diff_cladogram`、`plot_volcano`。
- 依赖包：LEfSe 内部实现、RF 需 `randomForest`/`rfPermute`、metagenomeSeq/ALDEx2/ancombc2/DESeq2/edgeR 等需各自安装；缺失时先安装再跑。

---

## 8. `trans_env` —— 环境因子关联

```r
t1 <- trans_env$new(dataset = mt_rare, add_data = env_data_16S[, 4:11])
# 或 env_cols = <sample_table 中的列号>
t1$cal_diff(group = "Group", method = "wilcox")
t1$cal_ordination(method = "dbRDA", use_measure = "bray")   # RDA / dbRDA / CCA
t1$cal_ordination_anova(); t1$cal_ordination_envfit()
t1$trans_ordination(adjust_arrow_length = TRUE)
t1$plot_ordination(plot_color = "Group")
t1$cal_mantel(use_measure = "bray"); t1$res_mantel
t1$cal_cor(method = "spearman"); t1$res_cor; t1$plot_cor()
t1$cal_autocor(group = "Group")
```

- `add_data`（额外环境表，行名样本）或 `env_cols`（`sample_table` 列）；缺失值可 `complete_na = TRUE` 插补；`standardize = TRUE` 标准化。
- `cal_cor`：`pearson/spearman/kendall/maaslin`；`p_adjust_type = "All"/"Taxa"/"Env"`；`by_group` 分组计算；`add_abund_table` 可塞入额外矩阵（如网络特征向量）。
- `cal_mantel` 支持偏 Mantel；`cal_vpa`/`plot_vpa` 方差分解；`plot_scatterfit` 相关散点+回归。

---

## 9. `trans_func` —— 功能注释/预测与功能冗余

```r
t1 <- trans_func$new(mt)
t1$cal_func(prok_database = "FAPROTAX")     # 或 "NJC19"
t1$cal_func(fungi_database = "FungalTraits")# 或 "FUNGuild"
t1$cal_func_FR(abundance_weighted = TRUE, perc = FALSE)
t1$res_func; t1$res_func_FR; t1$trans_func_FR()
t1$cal_spe_func(); t1$cal_spe_func_perc(abundance_weighted = TRUE); t1$plot_spe_func_perc()
# Tax4Fun2（需 rep_fasta、BLAST、参考库目录；见 06 章）
t1$cal_tax4fun2(...); t1$cal_tax4fun2_FRI(...)
```

- 原核：`FAPROTAX`（Louca 2016，基于分类文本匹配）、`NJC19`（代谢互作网络，种水平匹配）；真菌：`FUNGuild`、`FungalTraits`。
- 功能冗余（FR）：`cal_func_FR()` / `cal_spe_func_perc()`，可按丰度加权或非加权；结果可回填 `taxa_abund`/`taxa_abund$func` 继续做差异/作图（见 `14-Other_examples.Rmd` 的 FAPROTAX + differential test）。
- 注意：这是**预测**；数据库版本与覆盖度必须报告。

---

## 10. `trans_network` —— 共现网络（+ meconetcomp 多网络比较）

```r
t1 <- trans_network$new(dataset = mt, cor_method = "spearman", filter_thres = 0.001)
t1$cal_network(COR_p_thres = 0.01, COR_cut = 0.6, COR_optimization = FALSE)
t1$cal_module(method = "cluster_fast_greedy")
t1$cal_network_attr(); t1$get_node_table(); t1$get_edge_table()
t1$plot_network(); t1$plot_sum_links(method = "circlize"); t1$plot_taxa_roles()
t1$save_network(format = "gexf")
```

- `cor_method`：`bray`、`pearson`、`spearman`、`sparcc`、`bicor`、`cclasso`、`ccrepe`（后几者需相应包，如 `WDGCNA`/`NetCoMi`/`SpiecEasi`/`cCLasso`）。
- `network_method`：`COR`（默认，基于相关阈值）、`SpiecEasi`、`gcoda`、`FlashWeave`、`beemStatic`。
- `cal_network` 重要参数：`COR_p_thres`（p 阈值）、`COR_cut`（相关阈值）、`COR_optimization`（自动优化阈值，随机矩阵理论）；`cal_module` 支持 igraph 聚类方法（`cluster_fast_greedy`、`cluster_walktrap` 等，有向网络注意限制）。
- 网络属性：`cal_network_attr()`（平均度、聚类系数、密度、模块度等）；`cal_powerlaw()`、`random_network()` 检验度分布与随机网络对照；`cal_eigen()` 特征向量供 `trans_env` 关联。
- 多网络比较：`meconetcomp`（见 `11-meconetcomp.Rmd`）：模块度、拓扑属性、节点/边交集与 Jaccard、稳健性、脆弱性、内聚力、系统发育距离。

---

## 11. `trans_nullmodel` —— 群落构建/零模型

```r
t1 <- trans_nullmodel$new(mt, filter_thres = 0.0005, add_data = env_data_16S)
t1$cal_mantel_corr(use_env = "pH"); t1$plot_mantel_corr()
t1$cal_ses_betampd(runs = 500, abundance.weighted = TRUE)      # betaNRI
t1$cal_ses_betamntd(runs = 500, abundance.weighted = TRUE, null.model = "taxa.labels") # betaNTI
t1$cal_rcbray(runs = 1000)
t1$cal_process(use_betamntd = TRUE); t1$res_process
t1$cal_NST(method = "tNST", group = "Group", dist.method = "bray", abundance.weighted = TRUE)
```

- 结果：`res_ses_betampd`（betaNRI）、`res_ses_betamntd`（betaNTI）、`res_rcbray`、`res_process`（五类过程百分比）、`res_NST`。
- 大数据加速：`use_iCAMP = TRUE`（betaNTI，需 iCAMP）；`cal_NST` 需 NST 包。
- `cal_process` 的判读阈值：βNTI > 2 可变选择（heterogeneous/variable selection）；βNTI < −2 均质选择；|βNTI| < 2 且 RCbray > 0.95 扩散限制+漂变；RCbray < −0.95 均质扩散；|RCbray| < 0.95 漂变（详见 `statistics-guardrails.md`）。
- 其他：`cal_betampd()`/`cal_betamntd()` 原始 betaMNP/betaMNTD、`cal_NRI()`/`cal_NTI()`、`cal_Cscore()`。

---

## 12. `trans_classifier` —— 机器学习

```r
t1 <- trans_classifier$new(dataset = mt, y.response = "Group", x.predictors = "Genus")
t1$cal_split(prop.train = 3/4)
t1$cal_feature_sel(boruta.maxRuns = 300, boruta.pValue = 0.01)   # Boruta
t1$set_trainControl(method = "repeatedcv")
t1$cal_train(method = "rf")          # caret 方法名：rf、svmRadial 等
t1$cal_ROC(); t1$plot_ROC()
t1$plot_confusionMatrix(); t1$plot_feature_imp()
```

- `cal_preProcess(method = c("center","scale","nzv"))` 预处理；`cal_feature_sel` 需 `Boruta`；`cal_train` 的 `method` 为 caret 模型名；`rf` 会调 mtry/ntree。
- 回归任务：`y.response` 为连续变量（如 pH），其余类似。`cal_predict()` 新数据预测。
- 输出：`res_confus`、`res_ROC`、`res_feature_imp` 等；**注意**：`cal_split` 用固定随机种子，报告划分与交叉验证设置。

---

## 13. 其他类与扩展包（按需）

| 类/包 | 功能 | 主力方法 |
|---|---|---|
| `trans_phylo` | 环形系统发育树 + 多层注释环 | `plot_tree()`、`add_ring()`、`add_ring_labels()`、`add_rings_batch()`、`add_scale_bar()`、`add_highlight_clade()`、`add_clade_background()`、`add_clade_label()`、`save_plot()` |
| `trans_niche` | 生态位宽度/重叠 | `cal_niche_breadth()`、`cal_niche_overlap()`、`plot_niche_breadth()`、`plot_niche_overlap()`；OMI/hypervolume/TPD 变体 |
| `trans_mst` | 最小生成树（环境梯度/群落相似性骨架） | `cal_mst()`、`cal_mst_chain()`、`plot_mst()` |
| `trans_multiomics` | 多组学整合（DIABLO/sPLS） | `preprocess_data()`、`set_design()`、`run_diablo()`、`run_spls()`、`tune_model()`、`eval_performance()`、`get_features()`、`get_correlation()`、`get_stability()`、`plot_samples()`、`plot_loadings()`、`plot_cor_network()`、`plot_circos()`、`cal_transkingdom()`、`run_mediation()`、`export_bridge()` |
| `trans_metab` | 代谢组预处理、注释与微生物-代谢物关联 | 见 `06-Explainable_class.Rmd` 末节 |
| `trans_rarefy` | 稀释曲线/采样深度评估 | `plot_rarefy()` |
| `trans_ts`（mecodev） | 时间序列分析 | 见 `12-mecodev.Rmd` |
| `trans_gamma`（mecodev） | 中性模型/物种池参数 | 见 `12-mecodev.Rmd` |
| `betaturn`/`taxaturn`（mecoturn） | 成对/纵向的 β 与分类群变化 | 见 `13-mecoturn.Rmd` |
| `file2meco` | 外部结果导入/导出 | `qiime1meco()`、`qiime2meco()`、`humann2meco()`、`mpa2meco()`、`ncyc2meco()`、`phyloseq2meco()`、`meco2phyloseq()`、`vs2meco()`、`merge_microtable()` |

---

## 14. 附加依赖（用到再装）

常用 CRAN：`ggplot2`、`magrittr`、`data.table`、`dplyr`、`tibble`、`RColorBrewer`、`reshape2`、`igraph`、`ape`、`vegan`；扩展：`GUniFrac`（UniFrac）、`ggpubr`、`ggrepel`、`pheatmap`、`agricolae`（ANOVA 多重比较）、`FSA`（Dunn）、`randomForest`/`rfPermute`、`Boruta`/`caret`（ML）、`ggalluvial`、`ggtern`、`ggtree`/`aplot`/`ggh4x`、`GGally`、`cowplot`、`patchwork` 等；Bioconductor：`DESeq2`、`edgeR`、`metagenomeSeq`、`ALDEx2`、`ANCOMBC`、`Maaslin2`、`MicrobiomeStat`（LinDA）等；`phyloseq` 对象可由 file2meco 的 `phyloseq2meco()` 转换。安装顺序与国内镜像见 `01-intro.Rmd` 的「Dependence」小节。
