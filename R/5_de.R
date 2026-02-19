# 差异表达分析，支持 edgeR QLF / LRT 和 DESeq2

de <- function(ctx) {
  cfg <- ctx$cfg
  log <- ctx$log_msg
  de_cfg <- cfg$de
  
  rawdata <- ctx$rawdata
  group   <- ctx$group
  
  # 构建 DGEList & 过滤 & 标准化
  dge <- DGEList(counts = rawdata, group = group)
  dge <- calcNormFactors(dge, method = de_cfg$norm_method)
  keep <- filterByExpr(dge)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  log(sprintf("After filtering: %d genes", nrow(dge)))
  
  # Design matrix
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  # Contrast
  contrast_expr <- de_cfg$contrast
  con <- limma::makeContrasts(contrasts = contrast_expr, levels = design)
  log(sprintf("Contrast: %s", contrast_expr))
  
  # 选择 DE 方法
  if (de_cfg$method == "edgeR_QLF") {
    dge <- estimateDisp(dge, design, robust = TRUE)
    fit <- glmQLFit(dge, design)
    qlf <- glmQLFTest(fit, contrast = con)
    de_results <- as.data.frame(topTags(qlf, n = Inf, adjust.method = "BH"))
    log("Method: edgeR quasi-likelihood F-test")
    
  } else if (de_cfg$method == "edgeR_LRT") {
    dge <- estimateDisp(dge, design, robust = TRUE)
    fit <- glmFit(dge, design)
    lrt <- glmLRT(fit, contrast = con)
    de_results <- as.data.frame(topTags(lrt, n = Inf, adjust.method = "BH"))
    log("Method: edgeR likelihood ratio test")
    
  } else if (de_cfg$method == "DESeq2") {
    library(DESeq2)
    col_data <- data.frame(group = group, row.names = colnames(rawdata))
    dds <- DESeqDataSetFromMatrix(rawdata[keep, ], colData = col_data,
                                  design = ~ group)
    dds <- DESeq(dds)
    # 从 contrast 字符串解析 numerator/denominator
    parts <- trimws(strsplit(contrast_expr, "-")[[1]])
    de_results <- as.data.frame(
      results(dds, contrast = c("group", parts[1], parts[2]))
    )
    de_results <- de_results[order(de_results$pvalue), ]
    # 统一列名
    colnames(de_results)[colnames(de_results) == "log2FoldChange"] <- "logFC"
    colnames(de_results)[colnames(de_results) == "pvalue"] <- "PValue"
    colnames(de_results)[colnames(de_results) == "padj"] <- "FDR"
    log("Method: DESeq2 Wald test")
    
  } else {
    stop(sprintf("Unknown DE method: %s", de_cfg$method))
  }
  
  # 合并 gene ID mapping
  de_results$input_id <- rownames(de_results)
  if (!is.null(ctx$id_map)) {
    de_results <- merge(de_results, ctx$id_map,
                        by = "input_id", all.x = TRUE)
    rownames(de_results) <- de_results$input_id
  }
  
  log(sprintf("DE complete: %d genes tested", nrow(de_results)))
  
  # 构建表达矩阵logCPM)
  cpm_matrix     <- cpm(dge)
  log_cpm_matrix <- cpm(dge, log = TRUE,
                        prior.count = de_cfg$prior_count)
  
  # 存入
  ctx$dge            <- dge
  ctx$de_results     <- de_results
  ctx$cpm_matrix     <- cpm_matrix
  ctx$log_cpm_matrix <- log_cpm_matrix
  ctx
}