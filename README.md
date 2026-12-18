# 16S rRNA 扩增子分析：可复用 AI4S 工作流（microeco）

> D2RS 2026 秋季《人工智能应用》第三次作业 · AI4S 工作流与数据分析项目
> 作者：郭鹏涛（GitHub [@GPT-design-123](https://github.com/GPT-design-123)）· 2026-12-18

把 16S rRNA 基因扩增子测序数据的分析流程沉淀为一个**可复用的自定义 SKILL**（`skills/amplicon-16s-microeco/`），再**实际调用该 SKILL**，用 R 包 [microeco](https://github.com/ChiLiubio/microeco) 2.x 对官方 16S 示例数据集（90 个湿地土壤样本）完成从特征表到组成、α/β 多样性、差异丰度、环境关联、功能预测与共现网络的全流程复现。

- 🌐 在线报告（GitHub Pages）：<https://GPT-design-123.github.io/microeco-amplicon-ai4s/>
- 🧩 主 SKILL：`skills/amplicon-16s-microeco/SKILL.md`
- 🧪 实际调用脚本：`analysis/microeco_official_run.R`
- 📄 运行日志：`analysis/run.log`
- 📊 结果图表：`analysis/output/figures/`、`analysis/output/tables/`

---

## 1. 科研需求

16S 扩增子分析链条长：上游去噪/注释（QIIME 2、DADA2、mothur、USEARCH 等）之后，下游还要经历清洗过滤、标准化、多样性、差异检验、环境关联、功能预测、网络、零模型等环节，每一步都有多种可选方法与易踩的坑（如抽平争议、PERMANOVA 不配 PERMDISP、差异方法间结论不一致、共现网络非互作等）。

本项目要回答的是一个**工作流问题**而非单一生物学问题：

1. 能否把上述流程连同方法选择依据、统计护栏与报告规范，固化为一个**结构清晰、可复用**的 SKILL？
2. 这个 SKILL 能否**真实驱动**一次从数据到图表与结论的完整分析，且每一步产物可追溯、可复现？

## 2. 自建 SKILL 的设计

SKILL 位于 `skills/amplicon-16s-microeco/`，结构为「一个主入口 + 四份参考 + 两个脚本」：

| 文件 | 作用 |
|---|---|
| `SKILL.md` | 主入口：定位与边界、触发第一步、资源地图、阶段 0–9 工作流、路径分叉、最小代码骨架、关键决策速查表、交付与复现规范、Top 12 坑 |
| `references/literature.md` | 方法与软件文献（DOI 已核验）、Protocol 首选、按任务速查 |
| `references/classes-cheatsheet.md` | microeco 各类 API、关键参数与 `method` 取值 |
| `references/statistics-guardrails.md` | 标准化选择、差异方法对比、α/β/环境/网络/零模型阈值、报告清单、Methods 英文骨架 |
| `references/tutorial-map.md` | 官方教程 15 章 → 文件 → 关键函数速查 |
| `scripts/microeco_workflow_template.R` | 全流程模板（PHASE 0–12），内置示例数据可直接运行 |
| `scripts/check_microeco_env.R` | 环境与依赖自检 |

**SKILL 规定的阶段 0–9 工作流**：

| 阶段 | 内容 | 主要函数 / 方法 |
|---|---|---|
| 0 | 数据审计：样本数、特征数、分组、测序深度 | `sample_sums()`、分组核对 |
| 1 | 上游产物 → `microtable` | `microtable$new()`、`file2meco::*` |
| 2 | 清洗与过滤 | `filter_pollution()`、`tidy_taxonomy()`、`filter_taxa()` |
| 3 | 标准化 | `rarefy_samples()`、`trans_norm`（TSS/CLR/RCLR/CSS/GMPR/...） |
| 4 | 组成可视化 | `trans_abund`、`trans_venn` |
| 5 | α 多样性 | `trans_alpha`（Observed/Chao1/ACE/Shannon/Simpson/Pielou/Coverage） |
| 6 | β 多样性 | `trans_beta`（PCoA/NMDS、PERMANOVA、PERMDISP） |
| 7 | 差异丰度 | `trans_diff`（LEfSe、KW、Wilcox、ANCOM-BC2、ALDEx2、DESeq2、edgeR、linda…） |
| 8 | 解释与进阶 | `trans_env`、`trans_func`、`trans_network`、`trans_nullmodel`、`trans_classifier` |
| 9 | 出图、导出与复现 | 图（PDF+PNG）、表（CSV）、对象（RDS）、`sessionInfo.txt` |

**设计原则**：先审计再分析；每一步落盘可回查；统计护栏写进流程（PERMANOVA 必配 PERMDISP、共现 ≠ 互作、零模型阈值 |βNTI| > 2、功能预测注明数据库版本）；区分「描述 / 统计关联 / 预测 / 因果」；不编造未运行的输出。

## 3. 实际调用 SKILL 的过程

按 `SKILL.md` 的阶段 0–9，使用 `analysis/microeco_official_run.R`（SKILL 模板的实例化版本）在 **R 4.6.2 + microeco 2.5.0** 下运行，对 microeco 官方内置 16S 数据集（`otu_table_16S` 13 628 特征 × 90 样本；`sample_info_16S` 分 CW / IW / TW 三组各 30；`taxonomy_table_16S`、`phylo_tree_16S`、`env_data_16S` 8 个环境变量）完成：

1. **审计与过滤**：去除 34 个非细菌界特征、`filter_taxa(rel_abund = 1e-4, freq = 0.1)` 低丰度过滤后保留 **2 046 个特征**；
2. **抽平**：过滤后样本深度 5 942–28 066，按最小深度 **5 942** 抽平，**90/90 样本全部保留**（脚本把深度默认设置为 `min(sample_sums())`，避免固定 10 000 会丢掉 28 个样本的问题）；
3. **α 多样性**：9 个指数 + Kruskal-Wallis 组间检验 + FDR 校正；
4. **β 多样性**：Bray-Curtis 距离 → PCoA → PERMANOVA（999 次置换）→ PERMDISP；
5. **差异丰度**：LEfSe（LDA 得分 + FDR 校正）；
6. **环境关联**：db-RDA（8 个环境变量）+ 置换检验 + envfit；
7. **功能预测**：FAPROTAX v1.2.12；
8. **共现网络**：`trans_network` + `trans_cor` / Pearson 相关 + FDR 校正 + `cluster_fast_greedy` 模块划分 + 网络属性。

## 4. 核心结果

| 分析 | 结果 |
|---|---|
| 特征过滤 | 13 628 → **2 046** 特征（90 样本）；抽平深度 5 942，保留 90/90 样本 |
| α 多样性（KW + FDR） | 丰富度指数显著：Chao1 p.adj = 5.6e-6、ACE p.adj = 4.4e-6、Observed p.adj = 0.0050、Fisher p.adj = 0.0050、Coverage p.adj = 1.8e-6；Shannon（p.adj = 0.36）、Simpson（0.79）、Pielou（0.79）不显著 → 组间差异主要来自**丰富度**而非**均匀度** |
| β 多样性（Bray-Curtis） | PERMANOVA **R² = 0.232，F = 13.11，p = 0.001**；PERMDISP **p = 0.015**（置换检验两两：IW vs TW p = 0.003、CW vs TW 0.054、CW vs IW 0.495）→ 组间差异同时伴随组内离散度差异，报告时必须两者并列 |
| 差异丰度（LEfSe） | 共 60 个标志物（**CW 19 / IW 23 / TW 18**，阈值 LDA ≥ 4 且 q < 0.05）；代表：CW—Proteobacteria（LDA 4.89）、IW—Acidobacteria（4.87）、TW—Bacteroidetes（4.82） |
| 环境关联（db-RDA） | 依次检验显著：Temperature（F = 15.5，p = 0.001）、pH（6.61）、Precipitation（6.42）、TOC（4.38）、Conductivity（2.87）、NH4（2.47，p = 0.002）；NO3（p = 0.054）与 TN（p = 0.201）不显著 |
| 功能预测（FAPROTAX） | 53 个功能类群；组均值最高者为 chemoheterotrophy 等 |
| 共现网络 | 过滤后保留 181 特征参与相关过滤 → **118 节点 / 601 边**，平均度 10.19，平均路径长度 2.11，聚类系数 0.571，模块度 0.454 |

**图**（`analysis/output/figures/`，均为 PDF + PNG 双份）：

- `01_phylum_bar` 门水平群落组成
- `02_alpha_shannon` Shannon 多样性组间箱线图
- `03_pcoa_bray` Bray-Curtis PCoA
- `04_lefse_bar` LEfSe 标志物 LDA 得分
- `05_dbrda` db-RDA 与环境变量向量

**表**（`analysis/output/tables/`）：`alpha_diversity.csv`、`alpha_diff_KW.csv`、`permanova.csv`、`betadisper.txt`、`diff_lefse.csv`、`dbRDA_stats.txt`、`func_FR_FAPROTAX.csv`、`network_attr.csv`、`taxa_abund/*.csv`（7 个分类水平）、`beta_diversity/{bray,jaccard}.csv`。

## 5. 解释边界

- 本数据为**方法学演示**：分组（CW/IW/TW）与采样地的盐度、地理等混在一起，组间显著性只说明**关联**，不能归因于单一环境因子；
- PERMANOVA 显著的同时 PERMDISP 也显著 → 不能只报告「群落组成有差异」，必须说明组内离散度也不同；
- db-RDA 为**关联性**模型（RDA 类），不等于因果；
- FAPROTAX 为**基于分类的推断**，不是宏基因组实测功能；
- 共现网络边是**统计相关**，不代表真实互作；
- LEfSe 为单一差异方法，未做第二种方法（如 ANCOM-BC2 / ALDEx2）的敏感性分析，对组成数据的假阳性控制弱于基于模型的方法；
- 抽平（rarefaction）本身存在争议（McMurdie & Holmes 2014 vs Schloss 2024），这里取 rarefaction 是为与官方教程口径一致、并明确记录深度与保留样本数。

## 6. 本地复现

环境：R 4.6.2、microeco 2.5.0、ggplot2 4.0.5、vegan 2.7-8、igraph 2.3.4、ggrepel 0.9.8（详见 `analysis/output/sessionInfo.txt`）。

```r
install.packages("microeco")
install.packages("ggrepel")

# 环境自检
source("skills/amplicon-16s-microeco/scripts/check_microeco_env.R")

# 实际执行脚本（默认使用 microeco 内置 16S 数据，约 2–3 分钟）
source("analysis/microeco_official_run.R")
```

`analysis/microeco_official_run.R` 顶部的 `work_dir`、数据来源都可替换为自己的 `feature_table.csv` / `sample_table.csv` / `tax_table.csv` / `phylo_tree.tre`，即可用于新数据。

## 7. 仓库结构

```
.
├── README.md
├── index.html                      # GitHub Pages 报告页
├── styles.css
├── skills/
│   ├── amplicon-16s-microeco/      # 自建 SKILL
│   │   ├── SKILL.md
│   │   ├── references/{literature,classes-cheatsheet,statistics-guardrails,tutorial-map}.md
│   │   └── scripts/{microeco_workflow_template.R,check_microeco_env.R}
│   └── amplicon-16s-microeco.zip   # SKILL 分发包
└── analysis/
    ├── microeco_official_run.R     # 调用 SKILL 的分析脚本
    ├── run.log                     # 运行日志
    └── output/
        ├── figures/                # 5 张图（PDF + PNG）
        ├── tables/                 # 全部统计表
        └── sessionInfo.txt
```

## 8. 主要参考

- Liu C. et al. *microeco*: an R package for data mining of microbial community data. *FEMS Microbiol Ecol* 2021. doi:10.1093/femsec/fiaa255
- *microeco* 方法学论文: *Nature Protocols* 2026, doi:10.1038/s41596-025-01239-4; *iMeta* 2026, doi:10.1002/imt2.70132
- Bolyen E. et al. QIIME 2. *Nat Biotechnol* 2019 / *Curr Protoc Bioinformatics* 2020. doi:10.1002/cpbi.100
- Louca S. et al. FAPROTAX. *Science* 2016. doi:10.1126/science.aaf4507
