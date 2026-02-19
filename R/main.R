source("R/0_init.R")
source("R/1_fetch.R")
source("R/2_assign.R")
source("R/3_gene_id.R")
source("R/4_qc.R")
source("R/5_de.R")
source("R/6_export.R")

run_pipeline <- function(config_path = "config.yaml") {
  
  ctx <- init_project(config_path)
  ctx$log_msg("========== Pipeline START ==========")
  
  ctx <- fetch(ctx)
  ctx <- assign_group(ctx)
  ctx <- standardize_gene_id(ctx)
  if (isTRUE(ctx$cfg$qc$enabled)) {
    ctx <- qc(ctx)
  } else {
    ctx$log_msg("QC skipped (qc.enabled = false)")
  }
  ctx <- de(ctx)
  ctx <- export(ctx)
  
  ctx$log_msg("========== Pipeline COMPLETE ==========")
  ctx$log_msg(sprintf("Results in: %s/", ctx$dirs$results))
  ctx$log_msg(sprintf("Figures in: %s/", ctx$dirs$figures))
  
  invisible(ctx)
}

# ---- 执行 ----
ctx <- run_pipeline()