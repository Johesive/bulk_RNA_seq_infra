export <- function(ctx) {
  cfg <- ctx$cfg
  log <- ctx$log_msg
  de_cfg  <- cfg$de
  out_cfg <- cfg$output
  
  prefix <- if (!is.null(out_cfg$prefix)) out_cfg$prefix else cfg$geo_id
  res_dir <- ctx$dirs$results
  pro_dir <- ctx$dirs$processed
  
  de_results     <- ctx$de_results
  dge            <- ctx$dge
  log_cpm_matrix <- ctx$log_cpm_matrix
  group          <- ctx$group
  
  # 按阈值切分
  sig <- de_results[!is.na(de_results$FDR) &
                      de_results$FDR < de_cfg$fdr_cutoff, ]
  up   <- sig[sig$logFC > de_cfg$logfc_cutoff, ]
  down <- sig[sig$logFC < -de_cfg$logfc_cutoff, ]
  log(sprintf("Significant: %d (up: %d, down: %d)",
              nrow(sig), nrow(up), nrow(down)))
  
  up_top <- head(up[order(-up$logFC), ], de_cfg$top_n)
  
  # ---- 构建 log-CPM 表达矩阵（仅 DE 基因）----
  de_gene_ids <- rownames(de_results)
  valid_cols  <- intersect(colnames(log_cpm_matrix), de_gene_ids)
  expr_matrix <- data.frame(
    group = as.character(group),
    t(log_cpm_matrix[valid_cols, , drop = FALSE]),
    check.names = FALSE
  )
  
  # 导出函数
  save_obj <- function(obj, name) {
    for (fmt in out_cfg$formats) {
      fpath <- file.path(res_dir, sprintf("%s_%s.%s", prefix, name, fmt))
      if (fmt == "rda") {
        assign(name, obj)
        save(list = name, file = fpath)
      } else if (fmt == "csv") {
        if (is.data.frame(obj)) {
          write.csv(obj, fpath, row.names = TRUE)
        } else {
          log(sprintf("Skipping CSV for non-dataframe: %s", name), "WARN")
          next
        }
      }
    }
  }
  
  # 导出
  save_obj(de_results, "de_all")
  save_obj(up, "de_up")
  save_obj(down, "de_down")
  save_obj(up_top, paste0("de_up_top", de_cfg$top_n))
  save_obj(expr_matrix, "expr_matrix")
  
  dge_path <- file.path(pro_dir, paste0(prefix, "_dge.rda"))
  save(dge, file = dge_path)
  
  if (!is.null(ctx$id_map)) {
    save_obj(ctx$id_map, "gene_id_map")
  }
  
  # 运行参数记录
  params_log <- list(
    timestamp    = Sys.time(),
    geo_id       = cfg$geo_id,
    de_method    = de_cfg$method,
    norm_method  = de_cfg$norm_method,
    contrast     = de_cfg$contrast,
    fdr_cutoff   = de_cfg$fdr_cutoff,
    logfc_cutoff = de_cfg$logfc_cutoff,
    n_samples    = ncol(ctx$rawdata),
    n_genes_input   = nrow(ctx$rawdata),
    n_genes_tested  = nrow(de_results),
    n_sig           = nrow(sig),
    r_version    = R.version.string,
    seed         = cfg$seed
  )
  yaml::write_yaml(params_log,
                   file.path(ctx$dirs$logs, paste0(prefix, "_params.yaml")))
  
  ctx
}