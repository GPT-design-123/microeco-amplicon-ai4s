# 统计决策与防坑指南（16S 扩增子 / microeco）

> 目的：把「为什么这样做」和「审稿人会问什么」写在代码之前。每条结论给出来源线索，完整引文见 `literature.md`。

---

## 1. 数据审计（写代码前必做）

- [ ] 样本数、分组数、每组重复数（**n < 3 不做组间推断/机器学习**；差异检验每组最好 ≥ 5）。
- [ ] 测序深度分布：`mt$sample_sums()` 的最小/中位/最大；是否有深度相差 > 5–10 倍的样本或 < 1,000–5,000 reads 的样本；处理规则先定。
- [ ] 特征数、注释完整度：域/门/属水平可注释比例；是否含 `Unassigned`、`NA`、`uncultured`。
- [ ] 污染序列：`mitochondria`、`chloroplast`；阴性对照/空白是否含大量读数（低生物量样本需考虑 decontam 类工具）。
- [ ] metadata：分组列有无缺失/错拼；批次（DNA 提取、测序 lane、PCR 板）是否与分组混杂（🔴 混杂则无法用统计补救，只能说明）。
- [ ] 有没有 mock community / 阳性对照、阴性提取对照；是否需在报告中描述。
- [ ] 设计类型：横断面 vs 配对/纵向（重复测量 → 混合模型 / mecoturn）；是否嵌套（个体/位点）。

---

## 2. 标准化与 rarefaction：按目的选，不要一把尺子量到底

| 下游分析 | 推荐输入 | 说明 |
|---|---|---|
| α 多样性（Chao1/Shannon 等）、基于丰度的 β 距离（Bray-Curtis）、PERMANOVA | **等深度子采样**（`rarefy` 或 `SRS`）到统一深度；或 CLR 转换后的 Aitchison 距离 | 深度差异直接扭曲 richness 类指数与 Bray-Curtis；rarefy 仍有争议但可复现、可解释；须报告深度、种子、丢弃的样本 |
| 组成堆叠柱/热图/组均值柱 | 相对丰度（TSS / `cal_abund(rel = TRUE)`） | 仅作展示；不用于统计检验 |
| ANCOM-BC2、DESeq2、edgeR、metagenomeSeq、ALDEx2、MaAsLin2/3、LinDA | **原始计数**（使用各自内部归一化/模型） | **不要**先用 rarefied/TSS/CLR 再喂给这些方法（双重标准化），除非方法文档明确要求（如 ALDEx2 内部做 Monte-Carlo CLR 需原始计数） |
| KW/Wilcoxon/t 检验/ANOVA（高阶元相对丰度） | TSS/相对丰度（高阶元）或原始计数（OTU 级） | 秩方法对单调变换稳健，但仍受组成性影响；报告用的是哪种 |
| 网络（SparCC/SPIEC-EASI/cCLasso） | 原始计数或 TSS（组成感知方法内部处理） | 避免 rarefy（损失方差、影响相关结构）；`filter_thres` 过滤低丰度 |
| 机器学习（RF/SVM） | TSS/相对丰度（高阶元）或 CLR | 预处理只能基于训练折拟合（防泄漏） |

**rarefaction 争议一句话**：反对派认为丢弃数据、损失统计效能且不等同于计入组成性（McMurdie & Holmes 2014）；支持派认为不等深度比较 richness 更危险，且现代评估显示稀释仍可接受（Schloss 2024 mSphere；Willis 2019）。**务实做法**：α/β 主分析用 rarefy（或 SRS），报告深度与敏感性（如未稀释结果、CLR 结果），不把 rarefy 用于差异丰度。

**microeco 实现**：`mt$rarefy_samples(sample.size, method = "rarefy"/"SRS")`、`trans_norm$new(mt)$norm(method = "rarefy"/"srs"/"tss"/"clr"/"rclr"/"css"/"gmpr"/"tmm"/"rle"/"wrench"/"deseq2"/...)`。2.5.0 起 rarefy 默认无放回（`replace = FALSE`）。`cal_abund()` 内 TSS；`cal_betadiv()` 可先跑。

---

## 3. 差异丰度检验（最容易被审稿人挑）

**为什么方法结果不一致**：16S 数据是组成数据（相对丰度受总和约束）、稀疏（大量零）、过离散、零膨胀且测序深度参差。Nearing 等（2022, Nat Commun）在 38 个数据集上发现不同方法结果差异巨大，「没有放之四海皆准的最佳方法」。→ **预先指定主方法 + 用原理不同的 1–2 个方法做敏感性分析**，报告一致方向的特征，结论写成「在 X 方法中显著」，而不是「挑最漂亮的方法」。

| 方法族 | microeco `method` | 适合场景 | 注意 |
|---|---|---|---|
| 组成性/偏差校正 | `ancombc2`（ANCOM-BC2）、`linda`（LinDA） | 含协变量、多组、重复测量的组成数据 | 需 `ANCOMBC`/`MicrobiomeStat`；ANCOM-BC2 结构零/伪发现控制；输出 W 值/结构零；模型公式可调 |
| 负二项/泊松 GLM | `DESeq2`、`edgeR`、`metagenomeSeq`、`glmm`/`glmm_beta` | 计数型、组间倍数变化估计 | 16S 稀疏性/零膨胀可能使 DESeq2/edgeR 过于保守/膨胀；需说明；不要用 rarefied 计数；metagenomeSeq 需累积总和或零膨胀模型参数 |
| 组成/秩检验 | `ALDEx2_t`、`ALDEx2_kw`、`KW`、`KW_dunn`、`wilcox`、`t.test`、`anova`、`scheirerRayHare` | 稳健的组间差异、简单设计 | 非参数更适合偏态；KW_Dunn 多重比较需校正；t/ANOVA 假设检验前先看分布/方差齐性 |
| 回归/混合模型 | `lm`、`betareg`、`lme`、`glmm`、`glmm_beta`、`maaslin`（MaAsLin2/3） | 连续协变量、多因素、重复测量、配对设计、纵向 | 随机效应结构要合理（截距/斜率、嵌套）；比例数据 beta 回归需 (0,1) 变换；`formula` 语法；MaAsLin2/3 需包 |
| 判别/机器学习型 | `lefse`（LDA）、`rf`（随机森林重要性）、`VIP`（PLS-DA） | 生物标志物发现、组间判别特征 | **不是**组间检验：LEfSe 的 LDA 阈值主观（常 2 或 4）、RF/VIP 有方向混杂/过拟合风险；必须配合单变量检验与交叉验证，不能宣称因果 |
| 经典 meta 类 | `metastat` | 多发/富集特征 | 依赖分组清晰、样本量足够；输出 p 与 q 值 |

**必须做/必须报**：
- 多重比较校正（Benjamini–Hochberg FDR 为默认；在 `trans_diff` 内或后处理）；报告校正前后 p 与 q。
- 效应量 + 置信区间/丰度图（`plot_diff_bar`、`plot_diff_abund`、`plot_volcano`），不能只丢 p 值。
- 过滤低丰度特征（如 rel_abund ≥ 0.01%、出现率 ≥ 10% 等）须写清阈值与理由；声明在过滤前/后检验。
- 样本量/组重复、离散度、零比例；亚组比较避免 n 过小。
- LEfSe 结果补充 LDA 阈值、`alpha`、子组设置；`cladogram` 只用于展示。
- 对 OTU 级还是属级（`taxa_level = "Genus"` 或 `taxa_abund`）要写明；同一研究不要在不同阶元混着宣称。

---

## 4. α 多样性统计

- 先 rarefy 再算（或明确说明校正方式）。指数：Observed、Chao1、Shannon、Simpson、Pielou、PD（`cal_alphadiv(PD = TRUE)` 需树）。
- 两组：`wilcox`（非参数首选）或 `t.test`（近似正态/方差齐）；多组：`KW`（全局）+ `KW_dunn`（事后）；或 `anova` + 多重比较；多因素用 `formula`（如 `"Group+Type"`）但注意交互项/样本量。
- 报告统计量、p（校正后）、效应量/均值±SD（或中位数/IQR），图：`plot_alpha` 误差条/箱线 + 显著性字母。
- 不要用「Shannon 不显著所以群落相同」；α 与 β 回答不同问题。

---

## 5. β 多样性与排序

- **距离选择**：Bray-Curtis（丰度+组成）、Jaccard（presence/absence）、unweighted/weighted UniFrac（进化，需树与 GUniFrac）、Aitchison（CLR + Euclidean，组成感知）。先用 `mt$cal_betadiv()` 生成，再 `trans_beta$new(measure = ...)`。
- **排序**：PCoA（主方法）、NMDS（检查 stress；stress > 0.2 不可解释为二维代表）、PCA/DCA（需 Hellinger 等变换）、PLS-DA/OPLS-DA（判别式，需交叉验证且易过拟合）。图：`plot_ordination`（点/置信椭圆/中心点）。
- **PERMANOVA**（`cal_manova`）：报 pseudo-F、R²、p；置换数 ≥ 999；分组不平衡/交互设计要写 `by`、`strata`（如有）；显著的 R² 可能很小（如 3–5%），需同时报效应量。
- **离散度检查**：先 `cal_betadisper`（PERMDISP）；若组间离散度显著不同，PERMANOVA 显著可能来自离散度，而非位置差异 → 用不同排序/方法佐证或报告两者。
- **ANOSIM** 对不平衡/异质离散敏感，作为补充；**组间距离**：`cal_group_distance` + `cal_group_distance_diff`。
- **聚类**：`plot_clustering`（UPGMA 等），与排序一致。
- **混杂**：批次/深度与分组共线时不可通过统计归因；报告并尽量避免。

---

## 6. 环境关联（`trans_env`）

- 先选排序：约束排序（RDA/dbRDA/CCA）用于解释；物种数据先做合适变换（Hellinger/CLR）；环境变量共线性检查（相关性/VIF），避免过拟合（变量数 << 样本数）；`cal_ordination_anova` 检验整体模型，`cal_ordination_envfit` 各变量贡献。
- Mantel：基于距离矩阵；偏 Mantel 控制协变量；`cal_mantel` 可 `p_adjust_type`；置换次数够多。
- 相关分析：Spearman 常规；组成数据可用 SparCC/CLR 后相关；多重检验校正；样本量小时相关系数极不稳定。
- `cal_vpa` 方差分解解释量分配，但变量间共线时注意负/超 100% 解释量。
- 相关 ≠ 因果；不要用横断面相关推因果方向。

---

## 7. 共现网络（`trans_network` / `meconetcomp`）

**先回答四件事**：用哪些特征（丰度过滤阈值）？用哪种相关/网络推断（Pearson/Spearman/SparCC/SPIEC-EASI/cCLasso/FlashWeave）？阈值多少（p、r）、是否多重校正？样本量是否足够（经验上 ≥ 20–30 个样本；少于 20 极不稳定）？
- 组成数据优先组成感知方法（SparCC、SPIEC-EASI、cCLasso、FlashWeave）；Pearson/Spearman 需注意假相关与阈值敏感。
- 报告网络构建参数（方法、过滤、阈值、p 校正、软件版本），做随机网络对照（`random_network()`）与稳健性/子样本重抽（`meconetcomp` 的 robustness、vulnerability、cohesion）。
- 模块（`cal_module`）与角色（`plot_taxa_roles`、模块内连通度/参与系数）辅助描述；「keystone taxa」需谨慎（Banerjee 2018），拓扑中心性 ≠ 生态关键种。
- 共现/相关 ≠ 互作（Blanchet 2020；Röttjers & Faust 2018）：把网络当成假设生成工具。
- 比较不同分组网络用 `meconetcomp`（节点/边重叠、Jaccard、拓扑属性差异、稳健性），不要肉眼比图。
- 网络图用 GEXF 导出去 Gephi/Cytoscape 精修，或igraph/ggraph 出图；必须可复现。

---

## 8. 群落构建零模型（`trans_nullmodel`）

**主线（Stegen 2013 框架）**：

| 条件 | 推断过程 |
|---|---|
| βNTI > +2（|βNTI| > 2 且 > 0） | 可变选择（heterogeneous / variable selection） |
| βNTI < −2 | 均质选择（homogeneous selection） |
| |βNTI| < 2 且 RCbray > +0.95 | 扩散限制 + 漂变（dispersal limitation + drift） |
| |βNTI| < 2 且 RCbray < −0.95 | 均质扩散（homogenizing dispersal） |
| |βNTI| < 2 且 |RCbray| < 0.95 | 漂变主导（drift） |

- 用 `cal_ses_betamntd()` 得 βNTI、`cal_ses_betampd()` 得 βNRI（深枝 vs 末梢周转）、`cal_rcbray()` 得 RCbray；`cal_process(use_betamntd = TRUE)` 直接输出五类百分比 `res_process`。`cal_NST()`（tNST/pNST）给出另一种随机性度量（Ning 2019）。
- **关键参数**：`runs`（≥ 500–1000，报告）、`abundance.weighted`、`null.model`（`taxa.labels` 等，与假设匹配）、`filter_thres`、系统发育树质量（分类树/参考树？）。结果对模拟次数与零模型敏感，需敏感性分析。
- 需要可靠系统发育树（基于 rep-seq 建树；`ape::read.tree`），无树/树不准 → 不能用 βNTI 类指标。
- 限制：OTU/ASV 差异、树误差、空间自相关、环境选择未纳入时只能算「推断」；`iCAMP` 可分箱量化选择/扩散/漂变/异质化（`use_iCAMP = TRUE`），适合大矩阵。
- 统计推断应基于置换分布/零模型，不要只报一个数字。

---

## 9. 功能预测（`trans_func`）

- **FAPROTAX**：基于分类名单（属/种名）匹配生态功能；未培养/未注释类群无法预测；数据库偏海洋/氮循环等。
- **Tax4Fun2**：基于 16S 相似度与参考基因组；需 rep_fasta、参考库与 BLAST；对近源参考稀缺环境偏差大；对 16S 拷贝数敏感。
- **NJC19**：种水平代谢互作网络数据库；适合肠道/鼠；匹配严格。
- **FUNGuild / FungalTraits**：真菌功能 guild/性状；覆盖与置信度有限（FUNGuild 有 confidence ranking；FungalTraits 更全面但仍大量未知）。
- **PICRUSt2**（外部，未在 microeco 内）：需 rep-seq 与树；可给出 KEGG/MetaCyc 通路；与 Tax4Fun2 不互替。
- 共同红线：预测 ≠ 实测；报告数据库版本、覆盖比例、不可预测特征比例；结论用「预测/潜在功能」，关键结论需宏基因组、转录组或培养验证；不要用预测功能做精准定量比较。
- 功能冗余（`cal_func_FR`/`cal_spe_func`）：定义（功能数/分类单元、丰度加权 vs 非加权）必须写清，不能等同于「功能稳定性」。

---

## 10. 机器学习（`trans_classifier` 等）

- 数据划分：先 `cal_split(prop.train)`，特征选择（`cal_feature_sel`，Boruta）只在训练集做或嵌套 CV；超参数调优在训练折内；测试集/外部验证独立。
- 分类不平衡：看 sensitivity/specificity/balanced accuracy/AUC-PR，不只 accuracy；报告混淆矩阵与 ROC。
- 模型：RF、SVM（`svmRadial`）、弹性网等；`set_trainControl(method = "repeatedcv", number = ..., repeats = ...)`；加密交叉验证（如 5×5/10×10）。
- 过拟合与样本量：特征数 >> 样本数时尤其危险；独立验证集（另一批/另一种基质/另一研究）最有力；`trans_multiomics` 的 DIABLO 同样需要 CV 与 `tune_model`。
- 特征重要性（Gini/permutation）不稳定且相关特征间会「分摊」重要性；报告稳定性选择（多次重抽）。

---

## 11. 配对/纵向设计

- 同一受试者/位点多次采样 → 不独立；用配对检验（`betaturn` 的 paired Wilcoxon 等）或混合模型（`lme`/`glmm`，随机截距/斜率，必要时嵌套）；`trans_classifier` 的划分应按个体分组，避免同一人跨训练/测试（数据泄漏）。
- 时间序列：`trans_ts`、`mecodev`；`trans_multiomics` 的纵向/多组学需专门设计。

---

## 12. 报告清单（Results / Methods / 附件）

**Methods 必写**：测序区域与引物、平台；上游软件与版本（QIIME2/DADA2/mothur）、去噪/聚类参数、嵌合去除、注释数据库与分类器版本；过滤阈值（丰度、出现率、最小深度）、rarefaction 深度与种子、标准化方法；α 指数与检验、β 距离/排序/PERMANOVA 置换数与协变量、PERMDISP；差异方法（主方法+敏感性）、模型公式、p 校正；网络/零模型/功能预测的参数与版本；R 与所有包版本（`sessionInfo()`）。

**Results 必报**：样本与读数汇总；α/β 图 + 统计量 + 效应量；差异特征表（含效应量、q 值、方向、丰度）；敏感性分析结果；阴性对照/mock 结果（如有）；局限性（预测/相关性/样本量/批次）。

**附件**：分析代码（可重跑）、参数表、结果表（CSV）、`sessionInfo.txt`、图源数据、随机种子。

**Methods 英文骨架（填空）**：
> Raw paired-end reads were processed with [QIIME 2 v20xx.x / DADA2 v1.x / mothur v1.x] using [truncation/trimming parameters], and amplicon sequence variants (ASVs) were taxonomy-assigned against [SILVA 138 / Greengenes2 / RDP / UNITE v9.0] using a [naive Bayes classifier trained on the V4 region]. Downstream analyses were performed in R v4.x with microeco v2.x. After removing non-bacterial/archaeal, mitochondrial and chloroplast sequences, features with relative abundance < [x] in < [y]% of samples were discarded. For α and β diversity, samples were rarefied to [N] reads per sample with [seed = 123]; Bray–Curtis dissimilarities were ordinated by PCoA and group differences tested by PERMANOVA (9,999 permutations; R² = ..., P = ...) with PERMDISP used to assess dispersion homogeneity. Differential abundance was tested with [ANCOM-BC2] as the primary method ([formula/covariates]), and [ALDEx2 / MaAsLin2 / Wilcoxon] as sensitivity analyses; P values were adjusted by the Benjamini–Hochberg procedure (q < 0.05). [Network/null model/functional prediction details...].

---

## 13. 审稿常见质疑 → 应答要点

| 质疑 | 回应 |
|---|---|
| 为什么用 rarefy/不用 rarefy？ | 报深度影响；展示 rarefy 与未稀释/CLR 的敏感性；说明差异分析用原始计数、未用 rarefied |
| 为什么选这个差异方法？ | 预先指定 + 至少两种原理不同方法一致性；引用 Nearing 2022 表明方法敏感性；报效应量而非仅 p |
| 差异结果的假阳性？ | BH 校正、过滤阈值事先定、报 q 值、展示原始丰度分布；必要时独立队列验证 |
| PERMANOVA 显著性是离散度还是组成？ | 报 PERMDISP + 图；不同距离/排序；若离散度显著不同则措辞谨慎 |
| 网络说明什么？ | 共现非互作；报阈值/零模型/稳健性；结论限于假设生成；引用 Blanchet 2020 |
| 功能预测可信吗？ | 标注 prediction；数据库版本与覆盖度；关键功能用宏基因组/代谢组验证；不写实测 |
| 零模型阈值/随机化足够吗？ | 报 runs、null model、树来源、阈值（±2/±0.95）；敏感性分析 |
| 批次/混杂？ | 设计阶段避免；统计上报告，必要时纳入模型（如 `Group + Batch`）或分层置换；不能事后完全消除 |
| 样本量小？ | 明确为探索性；报效应量与 CI；避免过强因果/普适性声明 |
