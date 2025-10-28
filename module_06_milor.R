# ========================================
# 模块6: 差异丰度分析 (MiloR)
# ========================================

source("config.R")
source("utils.R")

# 主函数：MiloR差异丰度分析
run_milor_analysis <- function(seurat_obj = NULL, config = CONFIG) {
  
  log_message("========== Starting MiloR Differential Abundance Analysis ==========")
  
  if (!requireNamespace("miloR", quietly = TRUE)) {
    stop("miloR package is required but not installed. Please install: BiocManager::install('miloR')")
  }
  
  library(miloR)
  library(SingleCellExperiment)
  library(ggplot2)
  library(patchwork)
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$milor, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$milor, config$output$tables)
  
  # 如果没有提供对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading annotated Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds"))
  }
  
  # 检查是否有分组信息
  if (is.null(config$data$group1) || is.null(config$data$group2)) {
    log_message("No group information found in config, skipping MiloR analysis", level = "WARNING")
    return(NULL)
  }
  
  log_message("Converting Seurat object to SingleCellExperiment...")
  
  # 转换为SingleCellExperiment对象
  sce <- as.SingleCellExperiment(seurat_obj, assay = "RNA")
  
  # 添加PCA和UMAP
  if (!"PCA" %in% SingleCellExperiment::reducedDimNames(sce)) {
    log_message("Running PCA...")
    sce <- scater::runPCA(sce, subset_row = NULL, ncomponents = config$milor$d)
  }
  
  if (!"UMAP" %in% SingleCellExperiment::reducedDimNames(sce)) {
    log_message("Running UMAP...")
    sce <- scater::runUMAP(sce, dimred = "PCA")
  }
  
  log_message("Creating Milo object...")
  
  # 创建Milo对象
  milo <- Milo(sce)
  
  # 构建KNN图
  log_message("Building KNN graph...")
  milo <- buildGraph(milo, k = config$milor$k, d = config$milor$d, reduced.dim = "PCA")
  
  # 定义邻域
  log_message("Defining neighborhoods...")
  milo <- makeNhoods(milo, prop = 0.1, k = config$milor$k, d = config$milor$d, refined = TRUE)
  
  # 计算邻域大小和密度
  milo <- countCells(milo, meta.data = data.frame(colData(milo)), sample = "orig.ident")
  
  # 设计实验矩阵
  log_message("Setting up experimental design...")
  milo_design <- data.frame(colData(milo))[c(!duplicated(colData(milo)$orig.ident)),]
  milo_design <- distinct(milo_design)
  rownames(milo_design) <- milo_design$orig.ident
  
  # 根据分组设置条件
  milo_design$Condition <- NA
  milo_design[milo_design$orig.ident %in% config$data$group1, "Condition"] <- "Group1"
  milo_design[milo_design$orig.ident %in% config$data$group2, "Condition"] <- "Group2"
  
  if (any(is.na(milo_design$Condition))) {
    log_message("Some samples are not in the defined groups. Please check config.", level = "WARNING")
    return(NULL)
  }
  
  milo_design$Condition <- as.factor(milo_design$Condition)
  
  # 测试差异丰度
  log_message("Testing differential abundance...")
  da_results <- testNhoods(milo, design = ~ Condition, design.df = milo_design)
  
  # 可视化
  log_message("Creating visualizations...")
  
  # Nhood overlay plot
  milo <- buildNhoodGraph(milo)
  p1 <- plotNhoodGraphDA(milo, da_results, alpha = config$milor$alpha) +
    ggtitle("MiloR: Differential Abundance")
  smart_save_plot(p1, "milor_da_plot", output_fig_dir, format = config$plot$format)
  
  # Nhood size histogram
  p2 <- ggplot(data.frame(da_results), aes(x = Nhood_size)) +
    geom_histogram(bins = 50) +
    labs(x = "Nhood size", y = "Count", title = "MiloR: Nhood Size Distribution") +
    theme_minimal()
  smart_save_plot(p2, "milor_nhood_size", output_fig_dir, format = config$plot$format)
  
  # P-value distribution
  p3 <- ggplot(data.frame(da_results), aes(x = PValue)) +
    geom_histogram(bins = 50) +
    labs(x = "P-value", y = "Count", title = "MiloR: P-value Distribution") +
    theme_minimal()
  smart_save_plot(p3, "milor_pvalue_dist", output_fig_dir, format = config$plot$format)
  
  # FDR histogram
  p4 <- ggplot(data.frame(da_results), aes(x = SpatialFDR)) +
    geom_histogram(bins = 50) +
    labs(x = "Spatial FDR", y = "Count", title = "MiloR: Spatial FDR Distribution") +
    theme_minimal()
  smart_save_plot(p4, "milor_fdr_dist", output_fig_dir, format = config$plot$format)
  
  # 保存显著结果
  da_results_signif <- da_results[da_results$SpatialFDR < config$milor$alpha,]
  
  if (nrow(da_results_signif) > 0) {
    log_message(paste("Found", nrow(da_results_signif), "significantly DA nhoods"))
    
    # 提取细胞类型信息
    nhoods <- nhoods(milo)
    nhood_da <- nhoodIndex(milo)[da_results$PValue <= 0.01]
    
    # 将显著结果映射到细胞类型
    cell_types <- colData(milo)$celltype[match(colnames(milo), rownames(colData(sce)))]
    nhood_types <- apply(nhoods[, nhood_da, drop = FALSE], 2, function(x) {
      mode <- as(names(sort(table(cell_types[x > 0]), decreasing = TRUE)), "character")[1]
      return(mode)
    })
    
    da_results_signif$celltype <- nhood_types
    
    save_table(da_results_signif, "milor_significant_da_nhoods", output_tab_dir, format = "xlsx")
  }
  
  # 保存所有结果
  save_table(data.frame(da_results), "milor_all_da_results", output_tab_dir, format = "xlsx")
  
  # 保存对象
  save_rds_with_backup(milo, file.path(config$base_dir, config$output$root, config$output$milor, "milo_object.rds"))
  save_rds_with_backup(da_results, file.path(config$base_dir, config$output$root, config$output$milor, "milo_da_results.rds"))
  
  log_message("========== MiloR Analysis Completed ==========")
  
  return(list(
    milo = milo,
    da_results = da_results
  ))
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  milor_results <- run_milor_analysis()
}

