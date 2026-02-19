# QC 模块：library size、PCA outlier 检测、样本相关性、过滤前后统计

qc <- function(ctx) {
  cfg <- ctx$cfg
  log <- ctx$log_msg
  rawdata <- ctx$rawdata
  group   <- ctx$group
  fig_dir <- ctx$dirs$figures
  
  lib_sizes <- colSums(rawdata)
  
  # Library size 分布图
  p_lib <- ggplot(
    data.frame(sample = colnames(rawdata), lib_size = lib_sizes,
               group = group),
    aes(x = reorder(sample, lib_size), y = lib_size / 1e6, fill = group)
  ) +
    geom_col() +
    coord_flip() +
    labs(x = NULL, y = "Library size (millions)", title = "Library sizes") +
    theme_minimal()
  ggsave(file.path(fig_dir, "qc_library_sizes.pdf"), p_lib,
         width = 8, height = max(4, ncol(rawdata) * 0.25))
  log("Saved: qc_library_sizes.pdf")
  
  # 标记异常样本
  flagged <- character(0)
  if (!is.null(cfg$qc$min_lib_size)) {
    low <- colnames(rawdata)[lib_sizes < cfg$qc$min_lib_size]
    if (length(low) > 0) {
      log(sprintf("WARNING: %d samples below min library size: %s",
                  length(low), paste(low, collapse = ", ")), "WARN")
      flagged <- c(flagged, low)
    }
  }
  
  # PCA
  dge_tmp <- DGEList(counts = rawdata, group = group)
  dge_tmp <- calcNormFactors(dge_tmp, method = "TMM")
  log_cpm_tmp <- cpm(dge_tmp, log = TRUE, prior.count = cfg$de$prior_count)
  
  pca_res <- prcomp(t(log_cpm_tmp), center = TRUE, scale. = TRUE)
  pca_df <- data.frame(
    PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2],
    sample = colnames(rawdata), group = group
  )
  var_pct <- summary(pca_res)$importance[2, 1:2] * 100
  
  # 标记 PCA outlier
  for (pc in c("PC1", "PC2")) {
    mu <- mean(pca_df[[pc]])
    s  <- sd(pca_df[[pc]])
    outliers <- pca_df$sample[abs(pca_df[[pc]] - mu) >
                                cfg$qc$outlier_sd_threshold * s]
    if (length(outliers) > 0) {
      log(sprintf("WARNING: PCA outlier on %s (>%d SD): %s",
                  pc, cfg$qc$outlier_sd_threshold,
                  paste(outliers, collapse = ", ")), "WARN")
      flagged <- c(flagged, outliers)
    }
  }
  
  p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, label = sample)) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(size = 2.5, max.overlaps = 15) +
    labs(
      x = sprintf("PC1 (%.1f%%)", var_pct[1]),
      y = sprintf("PC2 (%.1f%%)", var_pct[2]),
      title = "PCA of log-CPM"
    ) +
    theme_minimal()
  ggsave(file.path(fig_dir, "qc_pca.pdf"), p_pca, width = 8, height = 6)
  log("Saved: qc_pca.pdf")
  
  # 样本相关性热图
  cor_mat <- cor(log_cpm_tmp, method = cfg$qc$correlation_method)
  pdf(file.path(fig_dir, "qc_sample_correlation.pdf"), width = 8, height = 7)
  heatmap(cor_mat, main = paste("Sample correlation (", 
                                cfg$qc$correlation_method, ")"))
  dev.off()
  log("Saved: qc_sample_correlation.pdf")
  
  # 过滤前后统计
  genes_before <- nrow(rawdata)
  keep <- filterByExpr(dge_tmp)
  genes_after <- sum(keep)
  log(sprintf("Gene filtering: %d → %d (removed %d low-expression genes)",
              genes_before, genes_after, genes_before - genes_after))
  
  # QC summary
  ctx$qc_summary <- list(
    lib_sizes       = lib_sizes,
    flagged_samples = unique(flagged),
    genes_before    = genes_before,
    genes_after     = genes_after,
    pca             = pca_res
  )
  
  if (length(ctx$qc_summary$flagged_samples) > 0) {
    log(sprintf("Total flagged samples: %s",
                paste(ctx$qc_summary$flagged_samples, collapse = ", ")),
        "WARN")
    log("Review QC plots before proceeding. Flagged samples are NOT auto-removed.")
  }
  
  ctx
}