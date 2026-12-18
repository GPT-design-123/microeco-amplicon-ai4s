# 16S rRNA 扩增子分析：文献、软件文档与 Protocol 清单

> 标注：★ = 首选/必读；DOI 已尽量用 Crossref / 本地仓库 / 出版商页面核对（2026-12）。写论文时请以期刊最新卷期为准。
> 本地已克隆的文档：`refs/microeco_tutorial/`（官方教程）、`refs/microeco/`（包源码）、`refs/file2meco/`（导入包）。

---

## 一、方法学杂志上的 Protocol / 指南（最先读这几篇）

1. ★ **Liu C, Mansoldo FRP, Li H, Vermelho AB, Zeng RJ, Li X, Yao M.** A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package. *Nature Protocols*, 2026, 21(4): 1300–1324. doi:10.1038/s41596-025-01239-4
   - 本技能的直接蓝本：扩增子（预处理/标准化、核心类群、α/β 多样性、差异检验、机器学习）+ 宏基因组 + 代谢组；代码与数据在 `github.com/ChiLiubio/microeco_protocol_v1`。
2. ★ **Liu C, Li X, Mansoldo FRP, et al.** microeco 2: A comprehensive R package for downstream analysis of microbiome omics data. *iMeta*, 2026, 5: e70132. doi:10.1002/imt2.70132
3. **Liu C, Cui Y, Li X, Yao M.** microeco: an R package for data mining in microbial community ecology. *FEMS Microbiology Ecology*, 2021, 97(2): fiaa255. doi:10.1093/femsec/fiaa255
4. ★ **Chong J, Liu P, Zhou G, Xia J.** Using MicrobiomeAnalyst for comprehensive statistical, functional, and meta-analysis of microbiome data. *Nature Protocols*, 2020, 15(3): 799–821. doi:10.1038/s41596-019-0264-1
   - 网页版零代码/低代码全流程的另一条路线；适合作为对照或教学演示。
5. ★ **Estaki M, Jiang L, Bokulich NA, et al.** QIIME 2 Enables Comprehensive End-to-End Analysis of Diverse Microbiome Data and Comparative Studies with Publicly Available Data. *Current Protocols in Bioinformatics*, 2020, 70(1): e100. doi:10.1002/cpbi.100
   - QIIME 2 从原始 reads 到可发表图的完整分步操作（含 ECAM 数据集）。
6. **Liu Y, et al.** Unveiling microbial communities with EasyAmplicon: A user-centric guide to perform amplicon sequencing data analysis. *iMetaOmics*, 2024. doi:10.1002/imo2.42
   - 面向 Windows/Linux/macOS、整合 USEARCH/VSEARCH 的「一条龙」扩增子流程与视频教程（`github.com/YongxinLiu/EasyAmplicon`）。
7. **Knight R, Vrbanac A, Taylor BC, et al.** Best practices for analysing microbiomes. *Nature Reviews Microbiology*, 2018, 16(7): 410–422. doi:10.1038/s41579-018-0029-9
8. **Wen T, et al.** The best practice for microbiome analysis using R. *Protein & Cell*, 2023, 14(10): 713–725. doi:10.1093/procel/pwad024
9. **Boshuizen HC, te Beest DE.** Pitfalls in the statistical analysis of microbiome amplicon sequencing data. *Molecular Ecology Resources*, 2022, 23: 539–548. doi:10.1111/1755-0998.13730
10. **Jin J, Yamamoto R, Shiroguchi K.** High-throughput identification and quantification of bacterial cells in the microbiota based on 16S rRNA sequencing with single-base accuracy using BarBIQ. *Nature Protocols*, 2024, 19: 207–239. doi:10.1038/s41596-023-00906-8
    - 单细胞/液滴条形码 16S 绝对定量；属于「不同技术路线」，不是常规群落分析必需。

---

## 二、上游：测序、质控、去噪/聚类、分类注释、参考数据库

### 2.1 平台与流程
- ★ **Bolyen E, Rideout JR, Dillon MR, et al.** Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nature Biotechnology*, 2019, 37(8): 852–857. doi:10.1038/s41587-019-0209-9
- **Caporaso JG, Kuczynski J, Stombaugh J, et al.** QIIME allows analysis of high-throughput community sequencing data. *Nature Methods*, 2010, 7(5): 335–336. doi:10.1038/nmeth.f.303
- ★ **Callahan BJ, McMurdie PJ, Rosen MJ, et al.** DADA2: High-resolution sample inference from Illumina amplicon data. *Nature Methods*, 2016, 13(7): 581–583. doi:10.1038/nmeth.3869
- **Callahan BJ, Sankaran K, Fukuyama JA, et al.** Bioconductor workflow for microbiome data analysis: from raw reads to community analyses. *F1000Research*, 2016, 5: 1492. doi:10.12688/f1000research.8986.2
- **Schloss PD, Westcott SL, Ryabin T, et al.** Introducing mothur: open-source, platform-independent, community-supported software for describing and comparing microbial communities. *Applied and Environmental Microbiology*, 2009, 75(23): 7537–7541. doi:10.1128/AEM.01541-09
- ★ **Kozich JJ, Westcott SL, Baxter NT, et al.** Development of a dual-index sequencing strategy and curation pipeline for analyzing amplicon sequence data on the MiSeq Illumina sequencing platform. *Applied and Environmental Microbiology*, 2013, 79(17): 5112–5120. doi:10.1128/AEM.01043-13
  - 经典「mothur MiSeq SOP」：湿实验双索引 + 下游质控/OTU/注释一体；mothur 官网有持续更新的 MiSeq SOP 页面。
- **Edgar RC.** UPARSE: highly accurate OTU sequences from microbial amplicon reads. *Nature Methods*, 2013, 10(10): 996–998. doi:10.1038/nmeth.2604
- **Edgar RC.** UNOISE2: improved error-correction for Illumina 16S and ITS amplicon sequencing. *bioRxiv*, 2016. doi:10.1101/081257（zOTU/ASV 路线；正式版集成于 USEARCH）
- **Amir A, McDonald D, Navas-Molina JA, et al.** Deblur rapidly resolves single-nucleotide community sequence patterns. *mSystems*, 2017, 2(2): e00191-16. doi:10.1128/mSystems.00191-16
- **Rognes T, Flouri T, Nichols B, et al.** VSEARCH: a versatile open source tool for metagenomics. *PeerJ*, 2016, 4: e2584. doi:10.7717/peerj.2584
- **Caporaso JG, Lauber CL, Walters WA, et al.** Global patterns of 16S rRNA diversity at a depth of millions of sequences per sample. *PNAS*, 2011, 108(Suppl 1): 4516–4522. doi:10.1073/pnas.1000080107（515F/806R V4 引物与 EMP 测序策略）
- **Thompson LR, Sanders JG, McDonald D, et al.** A communal catalogue reveals Earth's multiscale microbial diversity. *Nature*, 2017, 551: 457–463. doi:10.1038/nature24621（Earth Microbiome Project）

### 2.2 参考数据库与分类器
- **Quast C, Pruesse E, Yilmaz P, et al.** The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Research*, 2013, 41(D1): D590–D596. doi:10.1093/nar/gks1219
- **Glöckner FO, Yilmaz P, Quast C, et al.** 25 years of serving the microbes: a historical perspective of SILVA. *Journal of Biotechnology*, 2017, 261: 157–168.（SILVA 版本沿革）
- **DeSantis TZ, Hugenholtz P, Larsen N, et al.** Greengenes, a chimera-checked 16S rRNA gene database and workbench compatible with ARB. *Applied and Environmental Microbiology*, 2006, 72(7): 5069–5072. doi:10.1128/AEM.03006-05
- **McDonald D, Jiang Y, Balaban M, et al.** Greengenes2 unifies microbial data in a single reference tree. *Nature Biotechnology*, 2024, 42: 715–718. doi:10.1038/s41587-023-01845-1
- **Cole JR, Wang Q, Fish JA, et al.** Ribosomal Database Project: data and tools for high throughput rRNA analysis. *Nucleic Acids Research*, 2014, 42(D1): D633–D642. doi:10.1093/nar/gkt1244
- **Nilsson RH, Larsson KH, Taylor AFS, et al.** The UNITE database for molecular identification of fungi: handling dark taxa and parallel taxonomic classifications. *Nucleic Acids Research*, 2019, 47(D1): D259–D264. doi:10.1093/nar/gky1022（ITS 真菌）
- ★ **Bokulich NA, Kaehler BD, Rideout JR, et al.** Optimizing taxonomic classification of marker-gene amplicon sequences with QIIME 2's q2-feature-classifier plugin. *Microbiome*, 2018, 6: 90. doi:10.1186/s40168-018-0470-z
- **Robeson MS 2nd, O'Rourke DR, Kaehler BD, et al.** RESCRIPt: Reproducible sequence taxonomy reference database management. *PLOS Computational Biology*, 2021, 17(11): e1009581. doi:10.1371/journal.pcbi.1009581

### 2.3 污染与对照
- **Davis NM, Proctor DM, Holmes SP, et al.** Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomic data. *Microbiome*, 2018, 6: 226. doi:10.1186/s40168-018-0605-2（decontam）
- **Eisenhofer R, Minich JJ, Marotz C, et al.** Contamination in low microbial biomass microbiome studies: issues and recommendations. *Trends in Microbiology*, 2019, 27(2): 105–117. doi:10.1016/j.tim.2018.11.003

---

## 三、下游统计：组成性、标准化、多样性、差异丰度

### 3.1 数据对象与生态学 R 生态
- **McMurdie PJ, Holmes S.** phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLoS ONE*, 2013, 8(4): e61217. doi:10.1371/journal.pone.0061217
- **Xu S, et al.** MicrobiotaProcess: A comprehensive R package for deep mining microbiome. *The Innovation*, 2023, 4: 100388. doi:10.1016/j.xinn.2023.100388
- **vegan**（Oksanen J, et al.，CRAN 包，持续更新）：群落生态学排序/距离/置换检验的基础库，microeco 的底层依赖。
- **ape**（Paradis E, et al.）、**picante**（Kembel SW, et al. 2010, Bioinformatics 26:1463–1464）、**GUniFrac**（Chen J, et al. 2012, Bioinformatics 28:2106–2113）——树、进化距离与 UniFrac。
- **iCAMP**（Ning D, et al. 2020, *Nature Communications* 11: 4717, doi:10.1038/s41467-020-18560-z）——系统发育分箱的群落构建分析。

### 3.2 组成数据与标准化（必读）
- ★ **Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ.** Microbiome datasets are compositional: and this is not optional. *Frontiers in Microbiology*, 2017, 8: 2224. doi:10.3389/fmicb.2017.02224
- **Quinn TP, Erb I, Gloor G, et al.** Understanding sequencing data as compositions: an outlook and review. *Bioinformatics*, 2018, 34(16): 2870–2878. doi:10.1093/bioinformatics/bty175
- **Morton JT, Toran L, Edlund A, et al.** Uncovering the horseshoe effect in microbial analyses. *mSystems*, 2017, 2(1): e00166-16. doi:10.1128/mSystems.00166-16
- **Weiss S, Xu ZZ, Peddada S, et al.** Normalization and microbial differential abundance strategies depend upon data characteristics. *Microbiome*, 2017, 5: 27. doi:10.1186/s40168-017-0237-y
- ★ **McMurdie PJ, Holmes S.** Waste not, want not: why rarefying microbiome data is inadmissible. *PLOS Computational Biology*, 2014, 10(4): e1003531. doi:10.1371/journal.pcbi.1003531
- **Schloss PD.** Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. *mSphere*, 2024, 9: e00354-23. doi:10.1128/msphere.00354-23
- **Willis AD.** Rarefaction, alpha diversity, and statistics. *Frontiers in Microbiology*, 2019, 10: 2407. doi:10.3389/fmicb.2019.02407
- **Beule L, Karlovsky P.** Improved normalization of species count data in ecology by scaling with ranked subsampling (SRS). *PeerJ*, 2020, 8: e9593. doi:10.7717/peerj.9593

### 3.3 差异丰度检验（方法学必读）
- ★ **Nearing JT, Douglas GM, Hayes MG, et al.** Microbiome differential abundance methods produce different results across 38 datasets. *Nature Communications*, 2022, 13: 342. doi:10.1038/s41467-022-28034-z
- **Segata N, Izard J, Waldron L, et al.** Metagenomic biomarker discovery and explanation. *Genome Biology*, 2011, 12: R60. doi:10.1186/gb-2011-12-6-r60（LEfSe）
- **White JR, Nagarajan N, Pop M.** Statistical methods for detecting differentially abundant features in clinical metagenomic samples. *PLOS Computational Biology*, 2009, 5(4): e1000352. doi:10.1371/journal.pcbi.1000352（metastat）
- **Love MI, Huber W, Anders S.** Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 2014, 15: 550. doi:10.1186/s13059-014-0550-8
- **Paulson JN, Stine OC, Bravo HC, Pop M.** Differential abundance analysis for microbial marker-gene surveys. *Nature Methods*, 2013, 10: 1200–1202. doi:10.1038/nmeth.2658（metagenomeSeq）
- **Fernandes AD, Reid JN, Macklaim JM, et al.** ANOVA-like differential expression (ALDEx) analysis for mixed population RNA-Seq. *PLoS ONE*, 2013, 8(7): e67019. doi:10.1371/journal.pone.0067019
- **Lin H, Peddada SD.** Analysis of compositions of microbiomes with bias correction. *Nature Communications*, 2020, 11: 3514. doi:10.1038/s41467-020-17041-7（ANCOM-BC）
- **Lin H, Peddada SD.** Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods*, 2024, 21: 83–91. doi:10.1038/s41592-023-02092-7（ANCOM-BC2）
- **Mallick H, Rahnavard A, McIver LJ, et al.** Multivariable association discovery in population-scale meta-omics studies. *PLOS Computational Biology*, 2021, 17(11): e1009442. doi:10.1371/journal.pcbi.1009442（MaAsLin2）
- **Zhou H, He K, Chen J, Zhang X.** LinDA: linear models for differential abundance analysis of microbiome compositional data. *Genome Biology*, 2022, 23: 95. doi:10.1186/s13059-022-02655-5

### 3.4 排序与群落差异检验
- **Anderson MJ.** A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, 2001, 26(1): 32–46. doi:10.1111/j.1442-9993.2001.01070.pp.x（PERMANOVA）
- **Warton DI, Wright ST, Wang Y.** Distance-based multivariate analyses confound location and dispersion effects. *Methods in Ecology and Evolution*, 2012, 3(1): 89–101. doi:10.1111/j.2041-210X.2011.00127.x（PERMDISP）
- **Legendre P, Gallagher ED.** Ecologically meaningful transformations for ordination of species data. *Oecologia*, 2001, 129: 271–280. doi:10.1007/s004420100716（Hellinger 等变换）

---

## 四、机制与进阶：群落构建、网络、功能预测、机器学习

### 4.1 群落构建 / 零模型
- **Stegen JC, Lin X, Konopka AE, Fredrickson JK.** Stochastic and deterministic assembly processes in subsurface microbial communities. *ISME Journal*, 2012, 6: 1653–1664. doi:10.1038/ismej.2012.22
- ★ **Stegen JC, Lin X, Fredrickson JK, et al.** Quantifying community assembly processes and identifying features that impose them. *ISME Journal*, 2013, 7: 2069–2079. doi:10.1038/ismej.2013.93（βNTI + RCbray 框架）
- **Zhou J, Ning D.** Stochastic community assembly: does it matter in microbial ecology? *Microbiology and Molecular Biology Reviews*, 2017, 81(4): e00002-17. doi:10.1128/MMBR.00002-17
- **Ning D, Yuan M, Wu L, et al.** A quantitative framework reveals ecological drivers of grassland microbial community assembly in response to warming. *Nature Communications*, 2020, 11: 4717. doi:10.1038/s41467-020-18560-z（iCAMP）
- **Ning D, Deng Y, Tiedje JM, Zhou J.** A general framework for quantitatively assessing ecological stochasticity. *PNAS*, 2019, 116(34): 16892–16898.（NST）

### 4.2 共现网络
- **Faust K, Raes J.** Microbial interactions: from networks to models. *Nature Reviews Microbiology*, 2012, 10: 538–550. doi:10.1038/nrmicro2832
- **Friedman J, Alm EJ.** Inferring correlation networks from genomic survey data. *PLOS Computational Biology*, 2012, 8(9): e1002687. doi:10.1371/journal.pcbi.1002687（SparCC）
- **Kurtz ZD, Müller CL, Miraldi ER, et al.** Sparse and compositionally robust inference of microbial ecological networks. *PLOS Computational Biology*, 2015, 11(5): e1004226. doi:10.1371/journal.pcbi.1004226（SPIEC-EASI）
- **Fang H, Huang C, Zhao H, Deng M.** CCLasso: correlation inference for compositional data through Lasso. *Bioinformatics*, 2015, 31(19): 3172–3180. doi:10.1093/bioinformatics/btv349
- **Tackmann J, Matias Rodrigues JF, von Mering C.** Rapid inference of direct interactions in large-scale ecological networks from heterogeneous microbial sequencing data. *Cell Systems*, 2019, 9(3): 286–296.e8. doi:10.1016/j.cels.2019.08.002（FlashWeave）
- **Peschel S, Müller CL, von Mutius E, et al.** NetCoMi: network construction and comparison for microbiome data in R. *Briefings in Bioinformatics*, 2021, 22(4): bbaa290. doi:10.1093/bib/bbaa290
- **Banerjee S, Schlaeppi K, van der Heijden MGA.** Keystone taxa as drivers of microbiome structure and functioning. *Nature Reviews Microbiology*, 2018, 16: 567–576. doi:10.1038/s41579-018-0024-1
- ★ **Blanchet FG, Cazelles K, Gravel D.** Co-occurrence is not evidence of ecological interactions. *Ecology Letters*, 2020, 23(7): 1050–1063. doi:10.1111/ele.13525
- **Röttjers L, Faust K.** From hairballs to hypotheses–biological insights from microbial networks. *FEMS Microbiology Reviews*, 2018, 42(6): 761–780. doi:10.1093/femsre/fuy030

### 4.3 功能预测 / 功能冗余
- **Louca S, Parfrey LW, Doebeli M.** Decoupling function and taxonomy in the global ocean microbiome. *Science*, 2016, 353(6305): 1272–1277. doi:10.1126/science.aaf4507（FAPROTAX）
- **Douglas GM, Maffei VJ, Zaneveld JR, et al.** PICRUSt2 for prediction of metagenome functions. *Nature Biotechnology*, 2020, 38: 685–688. doi:10.1038/s41587-020-0548-6
- **Wemheuer F, Taylor JA, Daniel R, et al.** Tax4Fun2: prediction of habitat-specific functional profiles and functional redundancy based on 16S rRNA gene sequences. *Environmental Microbiome*, 2020, 15: 11. doi:10.1186/s40793-020-00358-7
- **Nguyen NH, Song Z, Bates ST, et al.** FUNGuild: an open annotation tool for parsing fungal community datasets by ecological guild. *Fungal Ecology*, 2016, 20: 241–248. doi:10.1016/j.funeco.2015.06.006
- **Põlme S, Abarenkov K, Henrik Nilsson R, et al.** FungalTraits: a user-friendly traits database of fungi and fungus-like stramenopiles. *Fungal Diversity*, 2020, 105: 1–16. doi:10.1007/s13225-020-00466-2
- **Lim R, et al.** Large-scale metabolic interaction network of the mouse and human gut microbiota. *Scientific Data*, 2020, 7: 204. doi:10.1038/s41597-020-0516-5（NJC19，microeco 内置）

### 4.4 机器学习
- **Breiman L.** Random forests. *Machine Learning*, 2001, 45: 5–32. doi:10.1023/A:1010933404324
- **Kursa MB, Rudnicki WR.** Feature selection with the Boruta package. *Journal of Statistical Software*, 2010, 36(11): 1–13. doi:10.18637/jss.v036.i11
- **Kuhn M.** Building predictive models in R using the caret package. *Journal of Statistical Software*, 2008, 28(5): 1–26. doi:10.18637/jss.v028.i05

---

## 五、软件文档 / 在线资源（URL）

| 资源 | 地址 | 用途 |
|---|---|---|
| microeco 教程 | https://chiliubio.github.io/microeco_tutorial/ | 官方 bookdown 教程（与本地 `refs/microeco_tutorial/docs/` 同源） |
| microeco 包 | https://github.com/ChiLiubio/microeco | 源码、Issue、版本更新（CRAN 亦可用） |
| microeco 协议代码 | https://github.com/ChiLiubio/microeco_protocol_v1 | Nature Protocols 2026 的完整脚本与数据 |
| file2meco | https://github.com/ChiLiubio/file2meco | QIIME/QIIME2/HUMAnN/MetaPhlAn/phyloseq 等结果导入 |
| microeco 依赖合集 | https://github.com/ChiLiubio/microeco_dependence | 一次性安装 GitHub 依赖包（Windows 需先装 Rtools） |
| QIIME 2 文档 | https://docs.qiime2.org/ | 安装、插件、教程（Amplicon 分发版） |
| QIIME 2 论坛 | https://forum.qiime2.org/ | 报错、参数、实践问答 |
| QIIME 2 数据资源 | https://data.qiime2.org/ | 预训练分类器、示例数据 |
| DADA2 教程 | https://benjjneb.github.io/dada2/tutorial.html | DADA2 官方入门；另见 big_data / ITS 教程 |
| mothur wiki / MiSeq SOP | https://mothur.org/wiki/miseq_sop/ | mothur 标准扩增子流程 |
| mothur 文档 | https://mothur.org/wiki/ | 命令手册、教程 |
| USEARCH 文档 | https://www.drive5.com/usearch/manual/ | UPARSE/UNOISE/OTU 表与注释 |
| VSEARCH | https://github.com/torognes/vsearch | 开源替代（去嵌合、聚类、SINTAX 等） |
| SILVA | https://www.arb-silva.de/ | 16S/18S 参考库与分类器训练素材 |
| Greengenes2 | https://greengenes2.ucsd.edu/ | 2022 版参考树/分类 |
| RDP | https://rdp.cme.msu.edu/ | 分类器与数据库 |
| UNITE | https://unite.ut.ee/ | 真菌 ITS 参考库 |
| EasyAmplicon | https://github.com/YongxinLiu/EasyAmplicon | 全流程脚本+教程+视频 |
| nf-core/ampliseq | https://nf-co.re/ampliseq | 基于 Nextflow 的可复现扩增子流水线（DADA2/QIIME2） |
| MicrobiomeAnalyst | https://www.microbiomeanalyst.ca/ | 网页版统计/功能/元分析（Nature Protocols 2020） |
| MecoToolkit | https://mecotoolkit.com/ | microeco 生态的在线/扩展工具入口 |
| Gephi | https://gephi.org/ | 网络可视化（配合 `save_network(format = "gexf")`） |
| vegan | https://cran.r-project.org/package=vegan | 排序/距离/置换检验文档 |
| phyloseq | https://joey711.github.io/phyloseq/ | 经典 R 微生物组数据包 |

---

## 六、按任务速查（先看哪几篇）

| 任务 | 首选资料 |
|---|---|
| 整体流程设计 / 用 microeco 写全套 R 代码 | microeco Nature Protocols 2026；本地 `refs/microeco_tutorial/`；本 skill 的 `scripts/microeco_workflow_template.R` |
| 从 FASTQ 到特征表 | QIIME 2 文档 + Curr Protoc 2020；DADA2 官网教程 + Nat Methods 2016；mothur MiSeq SOP（Kozich 2013） |
| 选参考库/分类器 | Bokulich 2018；RESCRIPt 2021；SILVA 2013 / Greengenes2 2024 |
| 低生物量/污染处理 | Davis 2018（decontam）；Eisenhofer 2019 |
| 标准化/rarefy 之争 | Gloor 2017；Weiss 2017；McMurdie 2014；Schloss 2024；Willis 2019 |
| 选差异丰度方法 / 回复审稿 | Nearing 2022；ANCOM-BC2（Lin & Peddada 2024）；MaAsLin2（Mallick 2021）；LinDA（Zhou 2022）；ALDEx2（Fernandes 2013） |
| PERMANOVA / 离散度 | Anderson 2001；Warton 2012 |
| 共现网络 | Faust & Raes 2012；Friedman & Alm 2012；Kurtz 2015；Tackmann 2019；Blanchet 2020（解释边界） |
| 群落构建 | Stegen 2013；Ning 2020（iCAMP）；Zhou & Ning 2017 |
| 功能预测 | Louca 2016（FAPROTAX）；Wemheuer 2020（Tax4Fun2）；Douglas 2020（PICRUSt2）；Nguyen 2016 / Põlme 2020（真菌） |
| 机器学习 / 生物标志物 | Breiman 2001；Kursa 2010（Boruta）；Kuhn 2008（caret）；以及 microeco `trans_classifier` 教程 05 章 |
| 纵向/配对设计 | microeco mecoturn 教程 13 章；混合模型（lme/glmm）与方法学综述 |
| 教学/低代码替代 | MicrobiomeAnalyst（Nat Protoc 2020）；EasyAmplicon（iMetaOmics 2024） |
