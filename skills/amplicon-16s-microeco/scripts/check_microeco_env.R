# =============================================================================
# microeco 分析环境自检脚本
# 用法：在 R/RStudio 中 source("check_microeco_env.R")，或 Rscript check_microeco_env.R
# 仅检查与打印建议，不会自动安装任何包。
# =============================================================================

r_ver <- getRversion()
cat("R 版本:", as.character(r_ver), "\n")
if (r_ver < "4.0.0") cat("  [提示] microeco 2.x 建议 R >= 4.0；Nature Protocols 流程建议 R >= 4.4。\n")

core <- c("microeco", "ggplot2", "magrittr", "R6", "data.table", "dplyr", "tibble",
          "scales", "RColorBrewer", "reshape2", "igraph", "ape", "vegan", "rlang",
          "grid", "lifecycle", "withr")
extra_cran <- c("file2meco", "GUniFrac", "ggpubr", "ggrepel", "pheatmap", "agricolae",
                "gridExtra", "picante", "mice", "GGally", "FSA", "randomForest",
                "ggdendro", "ggalluvial", "ggtern", "ggtree", "aplot", "ggh4x",
                "cowplot", "patchwork", "caret", "Boruta", "rfPermute")
extra_bioc <- c("DESeq2", "edgeR", "metagenomeSeq", "ALDEx2", "ANCOMBC", "Maaslin2",
                "MicrobiomeStat")

check_pkg <- function(p) {
  ok <- requireNamespace(p, quietly = TRUE)
  ver <- if (ok) as.character(utils::packageVersion(p)) else NA_character_
  data.frame(package = p, installed = ok, version = ver, stringsAsFactors = FALSE)
}

cat("\n--- 核心依赖 ---\n")
res_core <- do.call(rbind, lapply(core, check_pkg))
print(res_core, row.names = FALSE)

cat("\n--- 常用扩展（CRAN/GitHub）---\n")
res_extra <- do.call(rbind, lapply(extra_cran, check_pkg))
print(res_extra, row.names = FALSE)

cat("\n--- 差异丰度/统计扩展（Bioconductor）---\n")
res_bioc <- do.call(rbind, lapply(extra_bioc, check_pkg))
print(res_bioc, row.names = FALSE)

miss_core <- res_core$package[!res_core$installed]
miss_extra <- res_extra$package[!res_extra$installed]
miss_bioc <- res_bioc$package[!res_bioc$installed]

if (length(miss_core) > 0) {
  cat("\n[缺失核心包] 请先安装：\n")
  cat('  install.packages(c(', paste(sprintf('"%s"', miss_core), collapse = ", "), '))\n', sep = "")
  if ("microeco" %in% miss_core) {
    cat('  # 或安装开发版：remotes::install_github("ChiLiubio/microeco")\n')
  }
}

if (length(miss_extra) > 0) {
  cat("\n[缺失常用扩展，可按需安装]：\n")
  cat('  install.packages(c(', paste(sprintf('"%s"', setdiff(miss_extra, "file2meco")), collapse = ", "), '))\n', sep = "")
  if ("file2meco" %in% miss_extra) {
    cat('  # file2meco（建议从 GitHub 获取最新版）：remotes::install_github("ChiLiubio/file2meco")\n')
  }
}

if (length(miss_bioc) > 0) {
  cat("\n[缺失 Bioconductor 扩展，只在用对应差异方法时需要]：\n")
  cat('  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")\n')
  cat('  BiocManager::install(c(', paste(sprintf('"%s"', miss_bioc), collapse = ", "), '))\n', sep = "")
}

cat("\n--- 版本记录（贴入 Methods / 附件）---\n")
if (requireNamespace("microeco", quietly = TRUE)) {
  cat("microeco:", as.character(utils::packageVersion("microeco")), "\n")
  cat("R:", as.character(r_ver), "\n")
  cat("platform:", R.version$platform, "\n")
} else {
  cat("microeco 未安装，无法读取版本。\n")
}
cat("\n提示：microeco 的非 CRAN 依赖（GitHub 包）可用作者提供的合集包安装，见教程 01-intro.Rmd 的 Dependence 一节。\n")
