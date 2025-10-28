# ========================================
# 模块4: 轨迹分析 (Monocle3, Slingshot)
# ========================================

source("config.R")
source("utils.R")
# Monocle2轨迹分析
run_monocle2_trajectory <- function(seurat_obj, output_fig_dir, output_tab_dir, config) {
  
  log_message("Running Monocle2 trajectory analysis...")
  
  if (!requireNamespace("monocle", quietly = TRUE)) {
    log_message("monocle package not installed, skipping Monocle2 analysis")
    return(NULL)
  }
  detach(monocle3, unload = TRUE)
  library(monocle)
  
  # 获取表达数据、细胞和基因注释
  data <- GetAssayData(seurat_obj, assay = 'RNA', slot = 'counts')
  cell_metadata <- seurat_obj@meta.data
  gene_annotation <- data.frame(gene_short_name = rownames(data), row.names = rownames(data))
  
  # 构建AnnotatedDataFrame对象
  pd <- new("AnnotatedDataFrame", data = cell_metadata)
  fd <- new("AnnotatedDataFrame", data = gene_annotation)
  
  # 创建monocle CellDataSet对象
  monocle_cds <- newCellDataSet(as(as.matrix(data), "sparseMatrix"),
                                phenoData = pd,
                                featureData = fd,
                                lowerDetectionLimit = config$trajectory$lowerDetectionLimit,
                                expressionFamily = negbinomial.size())
  
  # 规范化与挑选高变基因
  monocle_cds <- estimateSizeFactors(monocle_cds)
  monocle_cds <- estimateDispersions(monocle_cds)
  
  monocle_cds <- detectGenes(monocle_cds, min_expr = config$trajectory$min_expression)
  expressed_genes <- row.names(subset(fData(monocle_cds), num_cells_expressed > nrow(cell_metadata) * config$trajectory$min_cellper))

  disp_table <- dispersionTable(monocle_cds)

  ordering_genes <- as.character(subset(disp_table,mean_expression >= config$trajectory$min_mean_expression & dispersion_empirical >= dispersion_fit)$gene_id)
  # 根据数据的某种分类进行差异分析
  diff_test_res <- differentialGeneTest(monocle_cds[ordering_genes,],fullModelFormulaStr = paste0("~",config$trajectory$celltype_column))
  # 筛选差异基因（q < qval_threshold并且属于之前计算的expressed_genes列表中）
  ordering_genes <- row.names (subset(diff_test_res, qval < config$trajectory$qval_threshold))
  ordering_genes <- intersect(ordering_genes, expressed_genes)
  monocle_cds <- setOrderingFilter(monocle_cds, ordering_genes)
  
  # 降维与聚类
  monocle_cds <- reduceDimension(monocle_cds, max_components = 2, method = 'DDRTree')
  monocle_cds <- orderCells(monocle_cds)
  saveRDS(monocle_cds,file=file.path(config$base_dir, config$output$root, config$output$trajectory, "monocle2_cds.rds"))

  # 保存轨迹图
  if (config$trajectory$celltype_column %in% colnames(cell_metadata)) {
    p1 <- plot_cell_trajectory(monocle_cds, color_by = config$trajectory$celltype_column)
  } else {
    p1 <- plot_cell_trajectory(monocle_cds, color_by = config$trajectory$celltype_column)
  }
  smart_save_plot(p1, paste0("monocle2_trajectory_plot_",config$trajectory$celltype_column), output_fig_dir, format = config$plot$format)
  
  # 保存pseudo时间
  pseudotime_tab <- data.frame(cell = rownames(pData(monocle_cds)),
                               pseudotime = monocle_cds$Pseudotime)
  write.csv(pseudotime_tab, file = file.path(output_tab_dir, "monocle2_pseudotime.csv"), row.names = FALSE)
  
  return(monocle_cds)
}


# Monocle3轨迹分析
run_monocle3_trajectory <- function(seurat_obj, output_fig_dir, output_tab_dir, config) {
  
  log_message("Running Monocle3 trajectory analysis...")
  
  if (!requireNamespace("monocle3", quietly = TRUE)) {
    log_message("monocle3 package not installed, skipping Monocle3 analysis")
    return(NULL)
  }
  
  library(monocle3)
  
  # 准备数据
  data <- GetAssayData(seurat_obj, assay = 'RNA', slot = 'counts')
  cell_metadata <- seurat_obj@meta.data
  gene_annotation <- data.frame(gene_short_name = rownames(data))
  rownames(gene_annotation) <- rownames(data)
  
  # 创建CDS对象
  cds <- new_cell_data_set(data,
                           cell_metadata = cell_metadata,
                           gene_metadata = gene_annotation)
  
  # 预处理
  cds <- preprocess_cds(cds, num_dim = 20)
  cds <- reduce_dimension(cds, preprocess_method = "PCA")
  
  # 导入Seurat的UMAP坐标
  cds.embed <- cds@int_colData$reducedDims$UMAP
  int.embed <- Embeddings(seurat_obj, reduction = "umap")
  int.embed <- int.embed[rownames(cds.embed), ]
  cds@int_colData$reducedDims$UMAP <- int.embed
  
  # 聚类和识别轨迹
  cds <- cluster_cells(cds, resolution = 0.004)
  cds <- learn_graph(cds)
  
  # 设置root细胞（如果有celltype列）
  if ("celltype" %in% colnames(pData(cds))) {
    # 选择主要细胞类型作为起点
    main_celltypes <- names(sort(table(pData(cds)$celltype), decreasing = TRUE))
    if (length(main_celltypes) > 0) {
      root_cells <- colnames(cds)[pData(cds)$celltype == main_celltypes[1]]
      cds <- order_cells(cds, root_cells = root_cells)
    } else {
      cds <- order_cells(cds)
    }
  } else {
    cds <- order_cells(cds)
  }
  
  # 可视化
  p1 <- plot_cells(cds, color_cells_by = 'celltype', 
                  show_trajectory_graph = FALSE,
                  label_groups_by_cluster = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  label_principal_points = FALSE) +
    ggtitle("Monocle3: Cell Types")
  
  smart_save_plot(p1, "monocle3_umap_celltype", output_fig_dir, format = config$plot$format)
  
  p2 <- plot_cells(cds, color_cells_by = 'celltype',
                  label_groups_by_cluster = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  label_principal_points = FALSE) +
    ggtitle("Monocle3: Trajectory")
  
  smart_save_plot(p2, "monocle3_trajectory", output_fig_dir, format = config$plot$format)
  
  p3 <- plot_cells(cds, color_cells_by = "pseudotime",
                  label_cell_groups = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  label_principal_points = FALSE) +
    scale_color_gradient(low = "#FFF9C4", high = "#FF9800") +
    ggtitle("Monocle3: Pseudotime")
  
  smart_save_plot(p3, "monocle3_pseudotime", output_fig_dir, format = config$plot$format)
  
  # 轨迹相关基因
  Track_genes <- graph_test(cds, neighbor_graph = "principal_graph", cores = min(10, config$parallel$n_cores))
  Track_genes_sig <- Track_genes %>% 
    top_n(n = 10, morans_I) %>%
    pull(gene_short_name) %>% 
    as.character()
  
  save_table(Track_genes, "monocle3_trajectory_genes", output_tab_dir, format = "xlsx")
  
  # 基因表达趋势图
  if (length(Track_genes_sig) > 0) {
    p4 <- plot_genes_in_pseudotime(cds[Track_genes_sig, ], 
                                   min_expr = 0.5, ncol = 2)
    
    smart_save_plot(p4, "monocle3_genes_pseudotime", output_fig_dir,
                    base_width = 8, base_height = 10, format = config$plot$format)
  }
  
  # 保存对象
  save_monocle_objects(cds, file.path(config$base_dir, config$output$root, config$output$trajectory))
  save_rds_with_backup(cds, file.path(config$base_dir, config$output$root, 
                                      config$output$trajectory, "monocle3_cds.rds"))
  
  return(cds)
}

# Slingshot轨迹分析
run_slingshot_trajectory <- function(seurat_obj, output_fig_dir, output_tab_dir, config) {
  
  log_message("Running Slingshot trajectory analysis...")
  
  if (!requireNamespace("slingshot", quietly = TRUE)) {
    log_message("slingshot package not installed, skipping Slingshot analysis")
    return(NULL)
  }
  
  library(slingshot)
  library(SingleCellExperiment)
  library(RColorBrewer)
  
  # 准备数据
  counts <- seurat_obj@assays$RNA@counts
  sim <- SingleCellExperiment(assays = List(counts = counts))
  
  # UMAP坐标
  umap <- seurat_obj@reductions$umap@cell.embeddings
  colnames(umap) <- c('UMAP-1', 'UMAP-2')
  reducedDims(sim) <- SimpleList(UMAP = umap)
  
  # Metadata
  meta <- seurat_obj@meta.data
  colData(sim)$sampleId <- meta$orig.ident
  if ("celltype" %in% colnames(meta)) {
    colData(sim)$subtype <- meta$celltype
  } else {
    colData(sim)$subtype <- meta$seurat_clusters
  }
  
  # 运行slingshot
  sim <- slingshot(sim,
                   clusterLabels = 'subtype',
                   reducedDim = 'UMAP',
                   start.clus = NULL,
                   end.clus = NULL)
  
  # 可视化所有轨迹
  rd <- reducedDims(sim)$UMAP
  colors <- colorRampPalette(brewer.pal(11, 'Spectral')[-6])(100)
  plotcol <- colors[cut(-sim$slingPseudotime_1, breaks = 100)]
  plotcol[is.na(plotcol)] <- "lightgrey"
  
  pdf(file = file.path(output_fig_dir, "slingshot_all_lineages.pdf"), width = 8, height = 8)
  plot(rd, col = plotcol, pch = 16, asp = 1, 
       xlab = "UMAP-1", ylab = "UMAP-2",
       main = "Slingshot: All Lineages")
  lines(SlingshotDataSet(sim), lwd = 2, col = brewer.pal(9, "Set1"))
  legend("topleft",
         legend = paste0("lineage", 1:length(slingLineages(sim))),
         col = brewer.pal(9, "Set1")[1:length(slingLineages(sim))],
         lwd = 2)
  dev.off()
  
  # 单独的轨迹
  for (i in 1:min(5, length(slingLineages(sim)))) {
    pdf(file = file.path(output_fig_dir, paste0("slingshot_lineage_", i, ".pdf")), 
        width = 6, height = 6)
    plot(rd, col = plotcol, pch = 16, asp = 1,
         xlab = "UMAP-1", ylab = "UMAP-2",
         main = paste("Slingshot: Lineage", i))
    lines(SlingshotDataSet(sim), linInd = i, lwd = 2, col = brewer.pal(9, "Set1")[i])
    dev.off()
  }
  
  log_message(paste("Pseudotime range:", 
                   round(min(sim$slingPseudotime_1, na.rm = TRUE), 2), "-",
                   round(max(sim$slingPseudotime_1, na.rm = TRUE), 2)))
  
  # 保存对象
  save_rds_with_backup(sim, file.path(config$base_dir, config$output$root, 
                                      config$output$trajectory, "slingshot_sim.rds"))
  
  return(sim)
}

# 主函数：轨迹分析
run_trajectory_analysis <- function(seurat_obj = NULL, config = CONFIG, 
                                   run_monocle3 = TRUE,
                                   run_slingshot = TRUE) {
  
  log_message("========== Starting Trajectory Analysis ==========")
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$trajectory, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$trajectory, config$output$tables)
  
  # 如果没有提供对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading annotated Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds"))
  }
  
  results <- list()
  
  # Monocle3
  if (run_monocle3) {
    results$monocle3 <- run_monocle3_trajectory(seurat_obj, output_fig_dir, output_tab_dir, config)
  }
  
  # Slingshot
  if (run_slingshot) {
    results$slingshot <- run_slingshot_trajectory(seurat_obj, output_fig_dir, output_tab_dir, config)
  }
  
  log_message("========== Trajectory Analysis Completed ==========")
  
  return(results)
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  trajectory_results <- run_trajectory_analysis()
}
