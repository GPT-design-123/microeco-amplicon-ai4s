---
name: amplicon-16s-microeco
version: 1.0.0
display_name: 16S 扩增子数据分析（microeco）
agent_created: true
description: 面向 16S rRNA 基因扩增子测序数据的分析工作流技能，以 R 包 microeco 2.x 及官方教程 / Nature Protocols 流程为蓝本，覆盖上游产物导入（QIIME 2、DADA2、mothur 等）、清洗与标准化、组成可视化、α/β 多样性、差异丰度检验、环境关联、功能预测、共现网络、群落构建零模型、机器学习与发表级出图汇报。当用户提到 16S、扩增子、amplicon、ASV/OTU 表、微生物组多样性、microeco、差异菌、LEfSe、ANCOM-BC、PCoA、PERMANOVA、Mantel、共现网络、FAPROTAX/PICRUSt2/Tax4Fun2，或询问扩增子分析流程、软件文档、Protocol 与文献时使用本技能。
---

# 16S rRNA 扩增子数据分析工作流（microeco 版）

## 1. 定位与边界

本技能把 16S rRNA 基因扩增子数据从「上游软件产物」带到「可写进 Methods/Results 的图表与统计结论」。

- **负责**：方案设计、数据审计、R/microeco 代码、参数选择、结果解读、出图、Methods 文案、文献与文档指路。
- **不负责**：湿实验、建库；原始 FASTQ 的质控/拼接/去噪/聚类/注释（由 QIIME 2、DADA2、mothur、USEARCH/VSEARCH、Deblur 等完成——本技能只负责与它们的衔接及文档入口）。
- **红线**：不编造结果、不虚构运行的输出、不伪称「已运行」。若当前环境没有 R 或 microeco，交付代码并明确标注「未执行」，同时给出安装/验证步骤。

## 2. 触发后的第一步

1. **分类诉求**：
   - 要文献/文档/Protocol 清单 → 读 `references/literature.md`。
   - 要分析方案或代码 → 走第 4–5 节流程，按需读 `references/classes-cheatsheet.md` 与 `scripts/microeco_workflow_template.R`。
   - 要选方法/审稿回复/结果解读 → 读 `references/statistics-guardrails.md`。
   - 报错/查参数 → 先在本地 `refs/microeco/R/<class>.R` 与教程 Rmd 中检索（见第 3 节命令）。
2. **确认数据现状**（一次问清，不要逐条盘问）：数据形态（FASTQ / feature table + taxonomy + tree / 已注释丰度表）、测序区域与引物、样本数与分组/重复、是否有 mock 与阴性对照、研究问题、目标期刊/图规格、R 是否可用。
3. **有数据文件就先读文件**（列数、样本名、分组列、总读数分布、物种前缀），再给方案；**不凭猜测套流程**。无数据时可用 microeco 内置示例数据演示，并明确说明是示例。

## 3. 本地文档与资源地图（已克隆，可直接读）

| 路径（相对工作区） | 内容 | 用法 |
|---|---|---|
| `refs/microeco_tutorial/` | microeco 官方教程 bookdown 源码（`01-intro.Rmd` … `15-Pipeline.Rmd`）、离线 HTML（`docs/index.html`）、示例数据（`basic_files/`）、结果示例（`Files/`） | 查用法首选；Rmd 里有可运行代码与解释 |
| `refs/microeco_tutorial/docs/index.html` | 教程离线网页版 | 浏览器打开可看图表 |
| `refs/microeco/` | microeco R 包源码（v2.5.1）：`R/microtable.R`、`R/trans_*.R`；`data/` 内置示例数据 | 查参数、默认值、方法实现 |
| `refs/file2meco/` | file2meco 导入包源码：`qiime1meco()`、`qiime2meco()`、`mpa2meco()`、`humann2meco()`、`physeq2meco()`、`tse2meco()`、`vs2meco()` 等 | 读上游软件输出 |
| `references/literature.md` | 文献/软件文档/Protocol 注释清单（含任务速查） | 写 Introduction/Methods/选工具 |
| `references/classes-cheatsheet.md` | microeco 各类的用途、关键方法、参数与注意点 | 写代码时查 API |
| `references/statistics-guardrails.md` | 标准化选择、rarefaction 争议、差异方法对比、PERMANOVA、网络、零模型、功能预测、报告清单 | 做决策与审稿回复 |
| `references/tutorial-map.md` | 教程 15 章 → 文件 → 关键函数速查表 | 定位「某功能在哪一章」 |
| `scripts/microeco_workflow_template.R` | 带阶段注释的全流程 R 模板（内置数据可直接跑） | 新项目起步 |
| `scripts/check_microeco_env.R` | 检查 R/依赖/microeco 版本并给出安装提示 | 环境排查 |

**查本地源码的常用命令**（Bash）：

```bash
grep -n "cal_ordination" refs/microeco_tutorial/04-Diversity-based_class.Rmd
grep -n "^#' @param" refs/microeco/R/trans_beta.R
grep -n "match.arg(method" refs/microeco/R/trans_diff.R
grep -rn "trans_network\$new" refs/microeco_tutorial/*.Rmd | head
```

> 版本说明：教程测试于 microeco v2.4.0/v2.5.0，包源码为 v2.5.1；API 在 2.x 间总体兼容，遇到差异以 `refs/microeco/R/` 与 `?类名` 为准（如 2.5.0 起 `rarefy`/`trans_norm` 的 `replace` 默认 `FALSE`）。

## 4. 工作流总览（阶段 0–9）

| 阶段 | 目标 | 核心对象/函数 | 主要产出 |
|---|---|---|---|
| 0 | 需求与数据审计 | 读表、`sample_sums()`、分组检查 | 数据审计笔记、分析计划 |
| 1 | 上游产物 → `microtable` | `microtable$new()`、`file2meco::*`、`tidy_taxonomy()` | `microtable` 对象（RDS） |
| 2 | 清洗与过滤 | `filter_pollution()`、`tidy_dataset()`、`filter_taxa()`、样本筛选 | 干净的 `microtable` |
| 3 | 标准化 | `trans_norm$new(...)$norm(method=)`、`rarefy_samples()` | 按分析目的分叉的标准化对象 |
| 4 | 组成与核心类群 | `trans_abund`、`trans_venn` | 堆叠柱/组均值柱/热图/维恩图 |
| 5 | α 多样性 | `cal_alphadiv()` → `trans_alpha` | 指数表、组间检验、箱线/误差图 |
| 6 | β 多样性 | `cal_betadiv()` → `trans_beta` | 距离矩阵、PCoA/NMDS、PERMANOVA/ANOSIM/PERMDISP |
| 7 | 差异丰度 | `trans_diff`（LEfSe、RF、KW、DESeq2、ANCOM-BC2、ALDEx2、MaAsLin 等） | 差异表、柱图、进化分支图、火山图 |
| 8 | 解释与进阶 | `trans_env`、`trans_func`、`trans_network`、`trans_nullmodel`、`trans_classifier`、`trans_phylo`、`trans_niche`、`trans_mst`、`trans_multiomics`、`meconetcomp`/`mecodev`/`mecoturn` | 环境关联、功能预测、网络、装配过程、模型评估等 |
| 9 | 出图、导出与复现 | `save_*`、`ggsave()`、`saveRDS()`、`sessionInfo()` | 图表+源数据+Methods+复现记录 |

**路径分叉（先问「数据到哪一步」）**

```
只有 FASTQ ──► QIIME2(+DADA2) / mothur MiSeq SOP / USEARCH-UNOISE3 / Deblur
                 └─► feature table + rep-seq + taxonomy + tree ──► file2meco::qiime2meco() 等
已有 OTU/ASV 表 + 注释表 + metadata ──► microtable$new() 直接构建
只有 phyloseq / TSE / HUMAnN2 / MetaPhlAn 对象 ──► file2meco 对应转换函数
```

## 5. 最小代码骨架（microeco 内置示例数据；完整版见模板脚本）

```r
library(microeco)
library(magrittr)
set.seed(123)

data(sample_info_16S); data(otu_table_16S); data(taxonomy_table_16S)
data(phylo_tree_16S);  data(env_data_16S)

# P1 构建对象（feature × sample；样本名对齐；分类前缀统一）
mt <- microtable$new(sample_table = sample_info_16S, otu_table = otu_table_16S,
                     tax_table = taxonomy_table_16S, phylo_tree = phylo_tree_16S)
mt$tax_table %<>% tidy_taxonomy
mt$filter_pollution(taxa = c("mitochondria", "chloroplast"))
mt$tidy_dataset()
mt$filter_taxa(rel_abund = 0.0001, freq = 0.1)   # 阈值需有依据并写进 Methods

# P3 标准化：α/β 多样性用等深度子采样；差异检验另用原始/相对丰度副本
mt_rare <- clone(mt); mt_rare$rarefy_samples(sample.size = min(mt$sample_sums()))  # 或按深度分布设固定值并记录被舍弃样本

# P4–P6 多样性
mt_rare$cal_abund(); mt_rare$cal_alphadiv(PD = FALSE); mt_rare$cal_betadiv(unifrac = FALSE)
t_alpha <- trans_alpha$new(dataset = mt_rare, group = "Group"); t_alpha$cal_diff(method = "KW")
t_beta  <- trans_beta$new(dataset = mt_rare, group = "Group", measure = "bray")
t_beta$cal_ordination(method = "PCoA", ncomp = 5); t_beta$cal_manova(manova_all = TRUE)

# P7 差异丰度（示例用 LEfSe；实际建议主方法 + 至少 1 种敏感性方法）
t_diff <- trans_diff$new(dataset = mt_rare, method = "lefse", group = "Group", alpha = 0.01)
t_diff$plot_diff_bar(threshold = 4)
```

**构建 `microtable` 的硬性格式**：`otu_table` 为 data.frame，行名=特征、列名=样本；`tax_table` 行名与 `otu_table` 行名一致；`sample_table` 行名=样本名且与 `otu_table` 列名有交集；分类列建议统一 `k__/p__/c__/o__/f__/g__/s__` 前缀；系统发育树用 `ape::read.tree()` 读入 Newick。样本名不要用纯数字。

## 6. 关键决策速查

| 场景 | 建议做法 | 不要做 |
|---|---|---|
| α 多样性组间比较 | 等深度子采样（`rarefy`）或 `SRS`；报告抽样深度与随机种子 | 不校正深度直接比 Chao1/Shannon |
| β 多样性排序 | Bray-Curtis/Jaccard（rarefy 后）或 Aitchison（CLR+Euclidean）；PCoA/NMDS | 把 NMDS 坐标当欧氏距离做参数检验 |
| PERMANOVA | `cal_manova()` 报 R²、p 值；同时跑 `cal_betadisper`/PERMDISP 排除离散度混杂；不平衡设计要说明 | 只报 p 值、忽略离散度与置换限制 |
| 差异丰度 | 先定主方法（如 ANCOM-BC2 或 MaAsLin2/DESeq2），再用 1–2 个原理不同的方法做敏感性；报效应量+校正 p | 对 rarefied 计数跑 DESeq2/ANCOM-BC2（双重标准化）；挑 p 最小的方法报 |
| 高分类阶元比较 | 用 `taxa_abund`（相对丰度）配合适合的方法；`taxa_level` 控制阶元 | 用 OTU 级工具直接套属级汇总却不说明 |
| 网络分析 | 样本量足够（经验上 ≥ 20–30）、组成感知方法（SparCC/SPIEC-EASI/cCLasso）优先、p 校正、做随机网络/稳健性对照 | 把共现当互作、只画一张「毛球图」就下结论 |
| 功能预测 | 明确是预测（FAPROTAX/Tax4Fun2/PICRUSt2）；报告数据库版本；关键结论需宏基因组/实验验证 | 把预测功能写成「实测功能」 |
| 机器学习 | 划分训练/测试、交叉验证、外部验证、报多种指标；特征选择放在训练集内 | 在全数据上选特征再交叉验证；只报准确率 |
| 群落构建 | βNTI 与 RCbray 联合判读（见 `statistics-guardrails.md`） | 仅用单一指数断言「选择/漂变主导」 |

## 7. 交付与复现规范

- **目录**：`data/raw/`（只读原件）、`R/`（按阶段编号脚本）、`output/`（`01_microtable.rds`、`alpha/`、`beta/`、`diff/`、`network/`、`figures/`、`tables/`）、`sessionInfo.txt`。
- **每个结论三件套**：图（PDF/PNG 300 dpi）+ 源数据表（CSV/TSV）+ 统计结果（检验方法、统计量、p/q 值、n）。
- **可复现**：固定 `set.seed()`；保存 `sessionInfo()` 与包版本；对象用 `saveRDS()`/`save()`；脚本从 00 编号可顺序重跑。
- **Methods 模板与报告清单**：见 `references/statistics-guardrails.md` 末节。
- **中文回复时的措辞**：区分「观察到的模式」「统计支持」「机制推测」；预测性结果注明预测。

## 8. 最容易踩的坑（Top 12）

1. 分类前缀/NA 未清洗 → 属级丰度出现 `g__`、`NA` 被当成真实分类。
2. `tax_table` 过滤后未 `tidy_dataset()` → 各表样本/特征不一致。
3. 过滤阈值（丰度、出现率、最小深度）拍脑袋且不报告；不同阈值改变结论。
4. 在同一分析里混用「原始计数」「TSS」「CLR」「rarefied」而不说明。
5. 分组重复数 < 3 仍做组间检验/机器学习。
6. 差异检验多重比较未校正，或只报未校正 p。
7. PERMANOVA 显著但离散度也显著不同（PERMDISP）却直接解释为「群落组成差异」。
8. LEfSe 的 LDA 阈值、随机森林的重要性被当成因果/方向性证据。
9. 网络边阈值（`COR_p_thres`、`COR_cut`）不说明、不校正、不做稳健性检验。
10. βNTI/RCbray 阈值（±2、±0.95）与分类口径不写清；`runs` 太少。
11. 功能预测数据库不注明版本，也不提示其仅为预测。
12. 用内置示例数据的结果冒充用户数据结果。

> 详细论证与原文出处见 `references/statistics-guardrails.md` 与 `references/literature.md`。
