# 项目初始化：配置、目录、日志、环境快照

# library下载及导入
required_packages <- list(
  cran = c("yaml", "dplyr", "ggplot2", "ggrepel"),
  bioc = c("edgeR", "DESeq2", "GEOquery", "AnnotationDbi", "org.Hs.eg.db",
           "limma")
)

check_and_load <- function(pkg_list) {
  missing <- list(cran = character(0), bioc = character(0))
  
  all_pkgs <- c(pkg_list$cran, pkg_list$bioc)
  all_types <- c(rep("cran", length(pkg_list$cran)),
                 rep("bioc", length(pkg_list$bioc)))
  
  for (i in seq_along(all_pkgs)) {
    pkg  <- all_pkgs[i]
    type <- all_types[i]
    
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      missing[[type]] <- c(missing[[type]], pkg)
    }
  }
  
  if (length(missing$cran) + length(missing$bioc) > 0) {
    msg <- "Missing packages:\n"
    if (length(missing$cran) > 0) {
      msg <- paste0(msg, sprintf(
        "  CRAN: install.packages(c(%s))\n",
        paste(sprintf('"%s"', missing$cran), collapse = ", ")
      ))
    }
    if (length(missing$bioc) > 0) {
      msg <- paste0(msg, sprintf(
        "  Bioc: BiocManager::install(c(%s))\n",
        paste(sprintf('"%s"', missing$bioc), collapse = ", ")
      ))
    }
    stop(msg, call. = FALSE)
  }
}

check_and_load(required_packages)



init_project <- function(config_path = "config.yaml") {
  # 加载配置
  cfg <- yaml::read_yaml(config_path)
  
  
  # 标准化目录结构
  dirs <- list(
    raw       = "data/raw",
    processed = "data/processed",
    results   = "results",
    figures   = "figures",
    logs      = "logs"
  )
  for (d in dirs) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  }
  
  
  # 随机种子
  set.seed(cfg$seed)
  
  
  # 日志系统
  log_file <- file.path(
    dirs$logs,
    paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
  )
  
  log_msg <- function(msg, level = "INFO") {
    entry <- sprintf("[%s] %s", level, msg)
    cat(entry, "\n")
    cat(entry, "\n", file = log_file, append = TRUE)
  }
  
  
  # 环境快照
  sink(file.path(dirs$logs, "session_info.txt"))
  sessionInfo()
  sink()
  
  log_msg(sprintf("GEO ID: %s", cfg$geo_id))
  log_msg(sprintf("Seed: %d", cfg$seed))
  
  
  # 返回全局上下文
  list(
    cfg     = cfg,
    dirs    = dirs,
    log_msg = log_msg
  )
}