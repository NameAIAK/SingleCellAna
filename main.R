# ========================================
# 主运行脚本 - 单细胞RNA测序数据分析流程
# ========================================
# 
# 使用说明：
# 1. 修改config.R文件中的参数
# 2. 运行 source("main.R")
# 3. 或运行特定模块：run_module(module_name)
#
# 日期：2025
# ========================================

# 加载配置和工具函数
source("config.R")
source("utils.R")

# 主分析流程
run_full_analysis <- function(config = CONFIG,
                              skip_qc = FALSE,
                              skip_clustering = FALSE,
                              skip_annotation = FALSE,
                              skip_trajectory = FALSE,
                              skip_cellchat = FALSE,
                              skip_milor = FALSE,
                              skip_scenic = FALSE,
                              skip_scvelo = FALSE,
                              skip_fastcnv = FALSE,
                              test_clustering_params = TRUE) {
  
  # 记录开始时间
  start_time <- Sys.time()
  log_message("========================================")
  log_message("Starting Single Cell RNA-seq Analysis Pipeline")
  log_message("========================================")
  
  # 创建输出目录结构
  log_message("Creating output directory structure...")
  create_output_dirs(config)
  
  # 设置工作目录
  setwd(config$base_dir)
  
  # 加载必要的包
  log_message("Loading required packages...")
  load_packages()
  
  # 设置并行计算
  if (config$parallel$use_parallel) {
    setup_parallel(config$parallel$n_cores)
  }
  
  # ========== 模块1: 数据加载和质量控制 ==========
  if (!skip_qc) {
    log_message("\n========================================")
    log_message("MODULE 1: Data Loading and Quality Control")
    log_message("========================================")
    
    source("module_01_data_loading_qc.R")
    seurat_obj <- run_data_loading_and_qc(config)
  } else {
    log_message("Skipping QC module, loading filtered object...")
    seurat_obj <- safe_read_rds(file.path(config$output$root, "seurat_obj.filtered.rds"))
  }
  
  # ========== 模块2: 降维聚类和批次校正 ==========
  if (!skip_clustering) {
    log_message("\n========================================")
    log_message("MODULE 2: Clustering and Batch Correction")
    log_message("========================================")
    
    source("module_02_clustering.R")
    seurat_obj <- run_clustering(seurat_obj, config, test_params = test_clustering_params)
  } else {
    log_message("Skipping clustering module, loading clustered object...")
    seurat_obj <- safe_read_rds(file.path(config$output$root, "seurat_obj.harmony.rds"))
  }
  
  # ========== 模块3: 细胞类型注释 ==========
  if (!skip_annotation) {
    log_message("\n========================================")
    log_message("MODULE 3: Cell Type Annotation")
    log_message("========================================")
    
    source("module_03_annotation.R")
    seurat_obj <- run_annotation(seurat_obj, config)
  } else {
    log_message("Skipping annotation module, loading annotated object...")
    seurat_obj <- safe_read_rds(file.path(config$output$root, "seurat_obj.annotated.rds"))
  }
  
  # ========== 模块4: 轨迹分析 ==========
  if (!skip_trajectory) {
    log_message("\n========================================")
    log_message("MODULE 4: Trajectory Analysis")
    log_message("========================================")
    
    source("module_04_trajectory.R")
    trajectory_results <- run_trajectory_analysis(
      seurat_obj, 
      config,
      run_monocle3 = TRUE,
      run_slingshot = TRUE
    )
  } else {
    log_message("Skipping trajectory module...")
    trajectory_results <- NULL
  }
  
  # ========== 模块5: 细胞通讯分析 ==========
  if (!skip_cellchat) {
    log_message("\n========================================")
    log_message("MODULE 5: Cell-Cell Communication Analysis")
    log_message("========================================")
    
    source("module_05_cellchat.R")
    cellchat_results <- run_cellchat_analysis(seurat_obj, config)
  } else {
    log_message("Skipping CellChat module...")
    cellchat_results <- NULL
  }
  
  # ========== 模块6: MiloR差异丰度分析 ==========
  if (!skip_milor) {
    log_message("\n========================================")
    log_message("MODULE 6: Differential Abundance Analysis (MiloR)")
    log_message("========================================")
    
    source("module_06_milor.R")
    milor_results <- run_milor_analysis(seurat_obj, config)
  } else {
    log_message("Skipping MiloR module...")
    milor_results <- NULL
  }
  
  # ========== 模块7: SCENIC转录因子活性分析 ==========
  if (!skip_scenic) {
    log_message("\n========================================")
    log_message("MODULE 7: Transcription Factor Activity (SCENIC)")
    log_message("========================================")
    
    source("module_07_scenic.R")
    scenic_results <- run_scenic_analysis(seurat_obj, config)
  } else {
    log_message("Skipping SCENIC module...")
    scenic_results <- NULL
  }
  
  # ========== 模块8: scVelo RNA Velocity分析 ==========
  if (!skip_scvelo) {
    log_message("\n========================================")
    log_message("MODULE 8: RNA Velocity Analysis (scVelo)")
    log_message("========================================")
    
    source("module_08_scvelo.R")
    scvelo_results <- run_scvelo_analysis(seurat_obj, config)
  } else {
    log_message("Skipping scVelo module...")
    scvelo_results <- NULL
  }
  
  # ========== 模块9: FastCNV拷贝数变异分析 ==========
  if (!skip_fastcnv) {
    log_message("\n========================================")
    log_message("MODULE 9: CNV Analysis (FastCNV)")
    log_message("========================================")
    
    source("module_09_fastcnv.R")
    fastcnv_results <- run_fastcnv_analysis(seurat_obj, config)
  } else {
    log_message("Skipping FastCNV module...")
    fastcnv_results <- NULL
  }
  
  # ========== 完成 ==========
  end_time <- Sys.time()
  time_elapsed <- difftime(end_time, start_time, units = "mins")
  
  log_message("\n========================================")
  log_message("Pipeline Completed Successfully!")
  log_message(paste("Total time elapsed:", round(time_elapsed, 2), "minutes"))
  log_message("========================================")
  
  # 生成分析报告摘要
  generate_analysis_summary(config, seurat_obj, time_elapsed)
  
  # 返回所有结果
  return(list(
    seurat_obj = seurat_obj,
    trajectory_results = trajectory_results,
    cellchat_results = cellchat_results,
    fastcnv_results = fastcnv_results,
    milor_results = milor_results,
    scenic_results = scenic_results,
    scvelo_results = scvelo_results,
    config = config,
    time_elapsed = time_elapsed
  ))
}

# 运行特定模块
run_module <- function(module_name, config = CONFIG, test_params = TRUE) {
  
  setwd(config$base_dir)
  
  module_name <- tolower(module_name)
  
  if (module_name %in% c("qc", "1", "module1")) {
    source("module_01_data_loading_qc.R")
    return(run_data_loading_and_qc(config))
    
  } else if (module_name %in% c("clustering", "2", "module2")) {
    source("module_02_clustering.R")
    return(run_clustering(config = config, test_params = test_params))
    
  } else if (module_name %in% c("annotation", "3", "module3")) {
    source("module_03_annotation.R")
    return(run_annotation(config = config))
    
  } else if (module_name %in% c("trajectory", "4", "module4")) {
    source("module_04_trajectory.R")
    return(run_trajectory_analysis(config = config))
    
  } else if (module_name %in% c("cellchat", "5", "module5")) {
    source("module_05_cellchat.R")
    return(run_cellchat_analysis(config = config))
    
  } else if (module_name %in% c("milor", "6", "module6")) {
    source("module_06_milor.R")
    return(run_milor_analysis(config = config))
    
  } else if (module_name %in% c("scenic", "7", "module7")) {
    source("module_07_scenic.R")
    return(run_scenic_analysis(config = config))
    
  } else if (module_name %in% c("scvelo", "8", "module8")) {
    source("module_08_scvelo.R")
    return(run_scvelo_analysis(config = config))
    
  } else if (module_name %in% c("fastcnv", "9", "module9", "cnv")) {
    source("module_09_fastcnv.R")
    return(run_fastcnv_analysis(config = config))
    
  } else {
    stop(paste("Unknown module:", module_name,
               "\nAvailable modules: qc, clustering, annotation, trajectory, cellchat, milor, scenic, scvelo, fastcnv"))
  }
}

# 生成分析报告摘要
generate_analysis_summary <- function(config, seurat_obj, time_elapsed) {
  
  log_message("Generating analysis summary...")
  
  summary_file <- file.path(config$base_dir, config$output$root, "ANALYSIS_SUMMARY.txt")
  
  sink(summary_file)
  
  cat("========================================\n")
  cat("Single Cell RNA-seq Analysis Summary\n")
  cat("========================================\n\n")
  
  cat("Analysis Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("Total Time Elapsed:", round(time_elapsed, 2), "minutes\n\n")
  
  cat("----------------------------------------\n")
  cat("Input Data\n")
  cat("----------------------------------------\n")
  cat("Samples:", paste(config$data$sample_names, collapse = ", "), "\n")
  cat("Species:", config$data$species, "\n\n")
  
  cat("----------------------------------------\n")
  cat("QC Parameters\n")
  cat("----------------------------------------\n")
  cat("Min genes per cell:", config$qc$min_genes, "\n")
  cat("Max genes per cell:", config$qc$max_genes, "\n")
  cat("Max MT%:", config$qc$max_mt, "\n\n")
  
  if (!is.null(seurat_obj)) {
    cat("----------------------------------------\n")
    cat("Final Cell Counts\n")
    cat("----------------------------------------\n")
    cat("Total cells:", ncol(seurat_obj), "\n")
    cat("Cells by sample:\n")
    print(table(seurat_obj$orig.ident))
    cat("\n")
    
    if ("celltype" %in% colnames(seurat_obj@meta.data)) {
      cat("Cells by type:\n")
      print(table(seurat_obj$celltype))
      cat("\n")
    }
    
    cat("Number of clusters:", length(unique(seurat_obj$seurat_clusters)), "\n\n")
  }
  
  cat("----------------------------------------\n")
  cat("Output Files Location\n")
  cat("----------------------------------------\n")
  cat("Results directory:", file.path(config$base_dir, config$output$root), "\n")
  cat("  - QC results:", config$output$qc, "\n")
  cat("  - Clustering results:", config$output$clustering, "\n")
  cat("  - Annotation results:", config$output$annotation, "\n")
  cat("  - Trajectory results:", config$output$trajectory, "\n")
  cat("  - CellChat results:", config$output$cellchat, "\n")
  cat("  - MiloR results:", config$output$milor, "\n")
  cat("  - SCENIC results:", config$output$scenic, "\n")
  cat("  - scVelo results:", config$output$scvelo, "\n")
  cat("  - FastCNV results:", config$output$fastcnv, "\n\n")
  
  cat("========================================\n")
  cat("Analysis Complete!\n")
  cat("========================================\n")
  
  sink()
  
  log_message(paste("Analysis summary saved to:", summary_file))
}

# 快速运行预设分析
run_quick_analysis <- function() {
  # 只运行QC、聚类
  run_full_analysis(
    skip_annotation = TRUE,
    skip_trajectory = TRUE,
    skip_cellchat = TRUE
  )
}

run_complete_analysis <- function() {
  # 运行所有模块
  run_full_analysis()
}

# 打印使用说明
print_usage <- function() {
  cat("\n========================================\n")
  cat("Single Cell Analysis Pipeline Usage\n")
  cat("========================================\n\n")
  
  cat("1. Run full analysis:\n")
  cat("   results <- run_full_analysis()\n\n")
  
  cat("2. Run quick analysis (QC + Clustering + Annotation only):\n")
  cat("   results <- run_quick_analysis()\n\n")
  
  cat("3. Run specific module:\n")
  cat("   obj <- run_module('qc')\n")
  cat("   obj <- run_module('clustering')\n")
  cat("   obj <- run_module('annotation')\n")
  cat("   obj <- run_module('trajectory')\n")
  cat("   obj <- run_module('cellchat')\n")
  cat("   obj <- run_module('milor')\n")
  cat("   obj <- run_module('scenic')\n")
  cat("   obj <- run_module('scvelo')\n")
  cat("   obj <- run_module('fastcnv')\n\n")
  
  cat("4. Run with custom skip options:\n")
  cat("   results <- run_full_analysis(\n")
  cat("     skip_qc = FALSE,\n")
  cat("     skip_clustering = FALSE,\n")
  cat("     skip_annotation = FALSE,\n")
  cat("     skip_trajectory = TRUE,\n")
  cat("     skip_cellchat = TRUE,\n")
  cat("     skip_milor = TRUE,\n")
  cat("     skip_scenic = TRUE,\n")
  cat("     skip_scvelo = TRUE,\n")
  cat("     skip_fastcnv = TRUE\n")
  cat("   )\n\n")
  
  cat("5. Test clustering parameters (循环测试不同Dim和Resolution):\n")
  cat("   results <- run_full_analysis(test_clustering_params = TRUE)\n")
  cat("   # Or disable parameter testing:\n")
  cat("   results <- run_full_analysis(test_clustering_params = FALSE)\n\n")
  
  cat("6. Test clustering parameters separately:\n")
  cat("   obj <- run_module('clustering', test_params = TRUE)\n\n")
  
  cat("7. Modify config.R before running to customize parameters\n\n")
  
  cat("========================================\n\n")
}

# 如果直接运行此脚本，显示使用说明
if (sys.nframe() == 0) {
  print_usage()
  cat("Ready to run analysis. Use one of the commands above.\n")
  cat("Example: results <- run_full_analysis()\n\n")
}

