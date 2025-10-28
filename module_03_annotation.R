# ========================================
# 模块3: 细胞类型注释
# ========================================

source("config.R")
source("utils.R")

# 主函数：细胞类型注释
run_annotation <- function(seurat_obj = NULL, config = CONFIG) {
  
  log_message("========== Starting Cell Type Annotation ==========")
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$annotation, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$annotation, config$output$tables)
  
  # 如果没有提供seurat对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading clustered Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.harmony.rds"))
  }
  
  # ========== 1. Marker基因DotPlot ==========
  log_message("Generating marker gene dotplots...")
  
  # 调整cluster顺序以便于注释
  seurat_obj@meta.data$seurat_clusters <- factor(
    seurat_obj@meta.data$seurat_clusters,
    levels = sort(as.numeric(levels(seurat_obj@meta.data$seurat_clusters)))
  )
  
  # DotPlot
  markers <- config$markers
  dotplot_result <- auto_dotplot(seurat_obj, markers, group_by = 'seurat_clusters')
  smart_save_plot(dotplot_result$plot, "01_marker_dotplot_all_clusters", output_fig_dir,
                  base_width = dotplot_result$width, base_height = dotplot_result$height,
                  format = config$plot$format)
  
  # FeaturePlot
  log_message("Generating feature plots...")
  featureplot_result <- auto_featureplot(seurat_obj, markers[1:min(12, length(markers))])
  smart_save_plot(featureplot_result$plot, "02_marker_featureplot", output_fig_dir,
                  base_width = featureplot_result$width, base_height = featureplot_result$height,
                  format = config$plot$format)
  
  # ========== 2. 细胞类型注释 ==========
  log_message("Annotating cell types...")
  
  # 根据marker基因表达模式进行注释
  # 这里需要根据实际的dotplot结果手动调整
  seurat_obj$celltype <- as.character(seurat_obj$seurat_clusters)
  
  # 示例注释逻辑（需要根据实际结果调整）
  # PT: 0,1,2,3,4,5,6,11,15
  # Prolif: 17
  # Stroma: 8
  # MD: 16
  # DCT: 14
  # Endo: 9,10
  # B: 7,12
  # NK: 13
  
  annotation_map <- list(
    'PT' = c(0, 1, 2, 3, 4, 5, 6, 11, 15),
    'Prolif' = c(17),
    'Stroma' = c(8),
    'MD' = c(16),
    'DCT' = c(14),
    'Endo' = c(9, 10),
    'B' = c(7, 12),
    'NK' = c(13)
  )
  
  for (cell_type in names(annotation_map)) {
    clusters <- annotation_map[[cell_type]]
    seurat_obj@meta.data[seurat_obj$seurat_clusters %in% clusters, ]$celltype <- cell_type
  }
  
  # 设置因子水平
  seurat_obj$celltype <- factor(
    seurat_obj$celltype,
    levels = c('PT', 'Prolif', 'Stroma', 'MD', 'DCT', 'Endo', 'B', 'NK')
  )
  
  Idents(seurat_obj) <- "celltype"
  
  # ========== 3. 可视化注释结果 ==========
  log_message("Visualizing annotated cell types...")
  
  # 颜色设置
  colors <- config$colors$celltype
  
  # UMAP by celltype
  p1 <- DimPlot(seurat_obj, group.by = "celltype", cols = colors, label = TRUE, raster = FALSE) +
    ggtitle("Cell Type Annotation")
  smart_save_plot(p1, "03_umap_celltype", output_fig_dir, format = config$plot$format)
  
  # Split by sample
  p2 <- DimPlot(seurat_obj, group.by = "celltype", split.by = 'orig.ident', 
                cols = colors, label = TRUE, raster = FALSE) +
    ggtitle("Cell Type by Sample")
  smart_save_plot(p2, "04_umap_celltype_split", output_fig_dir, 
                  base_width = 12, base_height = 6, format = config$plot$format)
  
  # DotPlot by celltype
  dotplot_result2 <- auto_dotplot(seurat_obj, markers, group_by = 'celltype')
  p3 <- dotplot_result2$plot + 
    scale_color_gradient2(low = "#F3E79F", mid = "white", high = "#E41A1C") +
    RotatedAxis()
  smart_save_plot(p3, "05_marker_dotplot_celltype", output_fig_dir,
                  base_width = dotplot_result2$width, base_height = dotplot_result2$height,
                  format = config$plot$format)
  
  # ========== 4. 细胞比例分析 ==========
  log_message("Calculating cell type proportions...")
  
  proportion_results <- plot_cell_proportion(
    seurat_obj,
    group_by = "celltype",
    split_by = "orig.ident",
    colors = colors
  )
  
  smart_save_plot(proportion_results$plot_percentage, "06_celltype_proportion_percentage", 
                  output_fig_dir, format = config$plot$format)
  smart_save_plot(proportion_results$plot_count, "07_celltype_proportion_count", 
                  output_fig_dir, format = config$plot$format)
  
  # 保存比例数据
  save_table(proportion_results$data_percentage, "celltype_proportion_percentage", 
            output_tab_dir, format = "xlsx")
  save_table(proportion_results$data_count, "celltype_proportion_count", 
            output_tab_dir, format = "xlsx")
  
  # ========== 5. 保存注释后的对象 ==========
  log_message("Saving annotated Seurat object...")
  
  save_rds_with_backup(
    seurat_obj, 
    file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds")
  )
  
  log_message("========== Cell Type Annotation Completed ==========")
  
  return(seurat_obj)
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  seurat_obj <- run_annotation()
}

