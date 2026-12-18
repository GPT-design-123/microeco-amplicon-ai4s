# microeco 教程章节速查（本地克隆）

根目录：`refs/microeco_tutorial/`（源码 Rmd 与离线 HTML `docs/index.html` 内容一致）
包源码：`refs/microeco/`（v2.5.1）｜数据导入包：`refs/file2meco/`

> 用法：先按主题定位章节 → 打开对应 Rmd 看可运行示例 → 需要参数细节时查 `refs/microeco/R/<class>.R` 的 roxygen 注释。

| 章节文件 | 主题 | 关键对象 / 函数 | 备注 |
|---|---|---|---|
| `01-intro.Rmd` | 背景、R6 类框架、安装与依赖（CRAN / Bioconductor / GitHub `microeco_dependence`、Gephi、Tax4Fun2）、MecoToolkit | `library(microeco)`、`?microtable` | 安装问题先看这里 |
| `02-basic_class.Rmd` | **microtable** 基础类：构建、清洗、过滤、丰度、稀释、α/β 距离、合并 | `microtable$new()`、`tidy_taxonomy()`、`filter_pollution()`、`tidy_dataset()`、`filter_taxa()`、`cal_abund()`、`save_abund()`、`rarefy_samples()`、`cal_alphadiv()`、`cal_betadiv()`、`merge_taxa()`、`merge_samples()`；末尾 `trans_norm`、`trans_rarefy` | 所有下游类的地基；数据格式要求在此章 |
| `03-Composition-based_class.Rmd` | 组成可视化与核心/共现类 | `trans_abund`（`plot_bar`、`plot_heatmap`、`plot_box`、`plot_line`、`plot_pie`、`plot_donut`、`plot_radar`、`plot_tern`）；`trans_venn`（`plot_venn`、`plot_bar`、`trans_comm` -> 样品-物种表） | 堆叠柱、组均值柱、冲积图、UpSet 风格图、维恩图 |
| `04-Diversity-based_class.Rmd` | α / β 多样性 | `trans_alpha$new()`、`cal_diff(method = "KW"/"KW_dunn"/"wilcox"/"t.test"/"anova")`、`plot_alpha()`；`trans_beta$new(group, measure)`、`cal_ordination(method = "PCoA"/"NMDS"/"PCA"/"DCA"/"PLS-DA"/"OPLS-DA")`、`plot_ordination()`、`cal_manova()`、`cal_anosim()`、`cal_betadisper()`、`cal_group_distance()`、`cal_group_distance_diff()`、`plot_group_distance()` | 组间距离比较、MANOVA/ANOSIM/PERMDISP、聚类 |
| `05-Model-based_class.Rmd` | 模型类 | `trans_diff`（差异丰度：LEfSe、RF、metastat、metagenomeSeq、KW/KW_dunn、wilcox、t.test、anova、Scheirer-Ray-Hare、DESeq2、edgeR、ALDEx2_t/kw、ANCOM-BC2、LinDA、MaAsLin、beta 回归、lme/glmm、VIP；`plot_diff_bar`、`plot_diff_abund`、`plot_diff_cladogram`、`plot_volcano`）；`trans_network`；`trans_nullmodel`；`trans_classifier` | 差异、网络、零模型、机器学习都在这一章 |
| `06-Explainable_class.Rmd` | 解释类 | `trans_env`（`cal_diff`、`cal_autocor`、`cal_ordination(RDA/dbRDA/CCA)`、`cal_ordination_anova`、`cal_ordination_envfit`、`trans_ordination`、`plot_ordination`、`cal_mantel`、`cal_cor`、`plot_cor`、`cal_vpa`、`plot_scatterfit`）；`trans_func`（`cal_func`、`cal_func_FR`、`trans_func_FR`、`cal_func_FR_comm`、`cal_spe_func`、`cal_spe_func_perc`、`plot_spe_func_perc`、`cal_tax4fun2`、`cal_tax4fun2_FRI`）；`trans_metab`（代谢组） | 环境因子关联、功能预测/功能冗余、代谢物 |
| `07-1.Niche_visualization.Rmd` | 生态位与系统发育环形树 | `trans_niche`（`cal_niche_breadth`、`cal_niche_overlap`、`plot_niche_breadth`、`plot_niche_overlap`，OMI / hypervolume / TPD 变体）；`trans_phylo`（`plot_tree`、`add_ring`、`add_ring_labels`、`add_rings_batch`、`add_scale_bar`、`add_highlight_clade`、`add_clade_background`、`add_clade_label`、`save_plot`） | 环形注释树、生态位宽度/重叠 |
| `07-2.Multiomics_MST.Rmd` | 多组学整合与最小生成树 | `trans_multiomics`（`preprocess_data`、`set_design`、`run_diablo`、`run_spls`、`tune_model`、`eval_performance`、`get_features`、`get_correlation`、`get_stability`、`plot_*`、`cal_transkingdom`、`run_mediation`、`export_bridge`）；`trans_mst`（`cal_mst`、`cal_mst_chain`、`plot_mst`） | DIABLO/sPLS、跨组学网络、中介分析 |
| `08-file2meco.Rmd` | 外部工具结果导入 | `qiime1meco()`、`qiime2meco()`、`humann2meco(db = "MetaCyc"/"KEGG"/"gene")`、`mpa2meco()`、`ncyc2meco()`、`phyloseq2meco()`、`meco2phyloseq()`、`vs2meco()`；以及 Kraken2/Bracken 等 | QIIME2 示例：`abund_file_path`、`sample_table`、`taxonomy_table`、`phylo_tree`、`rep_fasta`、`auto_tidy` |
| `09-Otherdata.Rmd` | 其他数据集：真菌 ITS、宏基因组 HUMAnN、肠道数据 | 真菌：`fungi_database = "FungalTraits"`；宏基因组：`humann2meco(db = "KEGG")`；功能冗余示例 | 展示不同数据类型下的差别化用法 |
| `10-Notes.Rmd` | 使用技巧与常见问题 | `clone()`（深拷贝，勿用 `<-` 复制 R6 对象）、`save()`、Github Issues、`group order`、加图层、配色、修改对象、自定义输入 | 复制对象必须先 `clone()` |
| `11-meconetcomp.Rmd` | 多网络比较（扩展包 meconetcomp） | 构建网络列表、模块/拓扑属性、节点与边提取、节点/边交集、Jaccard、鲁棒性（robustness）、脆弱性（vulnerability）、内聚力（cohesion）、系统发育距离 | 分组网络比较先看此章 |
| `12-mecodev.Rmd` | 扩展分析（mecodev） | `trans_rarefy`、`trans_ts`（时间序列）、`trans_gamma`（中性模型/物种池） | 部分示例依赖 doMC（Windows 需换并行后端） |
| `13-mecoturn.Rmd` | 时间/配对数据变化（mecoturn） | `betaturn`、`taxaturn` 类；配对 Wilcoxon、混合模型 | 成对/纵向设计 |
| `14-Other_examples.Rmd` | 其他出图与技巧 | 自定义分类顺序、`tidy_taxonomy` 示例、未知类群显示、前缀问题、`ape` 树的使用、Mantel+相关热图、PCoA+箱线图、FAPROTAX+差异、RDA 结果输出、分组 betaNRI/betaNTI、用 `trans_alpha` 可视化分类丰度、自定义网络输入 | 出图改造首选参考 |
| `15-Pipeline.Rmd` | 管道（magrittr `%>%`）写法 | `microtable$new()%$%...` 风格、`trans_beta`、`trans_network`、`trans_classifier`、`trans_env`、`trans_func` 串联 | 管道中不要把返回 ggplot 的 `plot_*` 接在类对象链中间 |

**示例数据（`basic_files/`）**：`feature_table.csv`（OTU/ASV 表）、`sample_table.csv`（metadata）、`tax_table.csv`（注释）、`phylo_tree.tre`（Newick 树）。
**结果示例（`Files/`）**：`res_lefse.csv`、`cal_ses_betamntd.csv`、`cal_rcbray.csv`、`res_network_attr.csv`、`res_node_table.csv` 等，可用于对照输出格式。
