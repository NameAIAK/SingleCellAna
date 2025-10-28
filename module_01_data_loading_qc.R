# ========================================
# 模块1: 数据加载和质量控制
# ========================================

source("config.R")
source("utils.R")

# 主函数：数据加载和QC
run_data_loading_and_qc <- function(config = CONFIG) {
  
  log_message("========== Starting Data Loading and QC ==========")
  
  # 设置工作目录
  setwd(config$base_dir)
  
  # 创建输出目录
  output_fig_dir <- file.path(config$output$root, config$output$qc, config$output$figures)
  output_tab_dir <- file.path(config$output$root, config$output$qc, config$output$tables)
  create_output_dirs(config)
  
  # 加载包
  load_packages()
  
  # ========== 1. 读取数据 ==========
  log_message("Loading 10X data...")
  
  scRNAlist <- list()
  dir <- config$data$dir
  names(dir) <- config$data$sample_names
  sample_name <- config$data$sample_names
  
  group1 <- config$data$group1
  group2 <- config$data$group2
  
  for (i in 1:length(dir)) {
    log_message(paste("Reading sample:", sample_name[i]))
    counts <- Read10X(data.dir = dir[i])
    
    # 创建Seurat对象
    scRNAlist[[i]] <- CreateSeuratObject(
      counts = counts,
      min.cells = config$qc$min_cells,
      min.features = config$qc$min_genes
    )
    
    # 重命名细胞
    scRNAlist[[i]] <- RenameCells(scRNAlist[[i]], add.cell.id = sample_name[i])
    
    # 添加metadata
    scRNAlist[[i]]$group1 <- group1[i]
    scRNAlist[[i]]$group2 <- group2[i]
    
    log_message(paste("Sample", sample_name[i], "loaded:", ncol(scRNAlist[[i]]), "cells"))
  }
  
  # ========== 2. 合并数据 ==========
  log_message("Merging Seurat objects...")
  
#   seurat_obj <- merge(scRNAlist[[1]], y = scRNAlist[-1])
    if (length(scRNAlist) == 1) {
        seurat_obj <- scRNAlist[[1]]
        } else {
        seurat_obj <- scRNAlist[[1]]
        for (i in 2:length(scRNAlist)) {
            log_message(paste("Merging sample", i, "/", length(scRNAlist)))
            
            # 合并前检查内存
            start_mem <- pryr::mem_used()
            seurat_obj <- merge(seurat_obj, y = scRNAlist[[i]])
            end_mem <- pryr::mem_used()
            
            log_message(paste("Memory used by merge:", 
                            round((end_mem - start_mem) / 1024^3, 2), "GB"))
            
            # 合并后立即删除原对象并清理内存
            scRNAlist[[i]] <- NULL
            gc()
        }
    }
  
  
  log_message(paste("Total cells after merging:", ncol(seurat_obj)))
  
  # 保存原始对象
  save_rds_with_backup(
    seurat_obj, 
    file.path(config$output$root, "seurat_obj.raw.rds")
  )
  
  # ========== 3. 计算QC指标 ==========
  log_message("Calculating QC metrics...")
  
  # 根据物种选择pattern
  if (config$data$species == "mouse") {
    mt_pattern <- "^mt-"
    ribo_pattern <- "^Rp[sl]"
  } else {
    mt_pattern <- "^MT-"
    ribo_pattern <- "^RP[SL]"
  }
  
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = mt_pattern)
  seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = ribo_pattern)
  
  # ========== 4. QC可视化（过滤前）==========
  log_message("Generating QC plots before filtering...")
  
  # 核糖体基因百分比
  p_ribo <- VlnPlot(seurat_obj, features = "percent.ribo", group.by = "orig.ident")
  smart_save_plot(p_ribo, "01_ribo_percent", output_fig_dir, format = config$plot$format)
  
  # QC指标小提琴图
  qc_plots <- VlnPlot(
    seurat_obj, 
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
    ncol = 3, 
    group.by = "orig.ident"
  ) & theme(plot.title = element_text(size = 10))
  
  smart_save_plot(qc_plots, "02_qc_violin_before", output_fig_dir, 
                  base_width = 12, base_height = 6, format = config$plot$format)
  
  # 相关性散点图
  plot1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
    geom_hline(yintercept = config$qc$max_mt, linetype = "dashed", color = "red")
  smart_save_plot(plot1, "03_count_mt_correlation", output_fig_dir, format = config$plot$format)
  
  plot2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
    geom_hline(yintercept = config$qc$min_genes, linetype = "dashed", color = "red") +
    geom_hline(yintercept = config$qc$max_genes, linetype = "dashed", color = "red")
  smart_save_plot(plot2, "04_count_feature_correlation", output_fig_dir, format = config$plot$format)
  
  # ========== 5. QC过滤 ==========
  log_message("Filtering cells based on QC metrics...")
  
  cat("\n过滤前的细胞计数:\n")
  print(table(seurat_obj$orig.ident))
  
  seurat_obj_filtered <- subset(
    seurat_obj, 
    subset = nFeature_RNA > config$qc$min_genes & 
             nFeature_RNA < config$qc$max_genes & 
             percent.mt < config$qc$max_mt
  )
  
  cat("\n过滤后的细胞计数:\n")
  print(table(seurat_obj_filtered$orig.ident))
  
  # ========== 6. 过滤统计 ==========
  log_message("Calculating filtering statistics...")
  
  filter_stats <- calculate_qc_stats(seurat_obj, seurat_obj_filtered)
  
  cat("\n过滤统计:\n")
  print(filter_stats)
  
  # 保存统计表格
  save_table(filter_stats, "QC_stats", output_tab_dir, format = "xlsx")
  
  # ========== 7. QC可视化（过滤后）==========
  log_message("Generating QC plots after filtering...")
  
  p_qc_filter <- VlnPlot(
    seurat_obj_filtered, 
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
    ncol = 3, 
    group.by = "orig.ident"
  ) & theme(plot.title = element_text(size = 10))
  
  smart_save_plot(p_qc_filter, "05_qc_violin_after", output_fig_dir, 
                  base_width = 12, base_height = 6, format = config$plot$format)
  
  # ========== 8. 过滤前后对比 ==========
  log_message("Generating comparison plots...")
  
  filter_stats_long <- gather(filter_stats, key = "Filter_Status", 
                              value = "Cell_Count", Pre_Filtered, Post_Filtered)
  filter_stats_long$Filter_Status <- factor(filter_stats_long$Filter_Status, 
                                            levels = c('Pre_Filtered', 'Post_Filtered'))
  
  p_compare <- ggplot(filter_stats_long, aes(x = Sample, y = Cell_Count, fill = Filter_Status)) +
    geom_bar(stat = "identity", position = position_dodge()) +
    geom_text(aes(label = Cell_Count), vjust = -0.3, position = position_dodge(0.9), size = 3) +
    labs(title = "Cell Count Comparison", y = "Cell Number", x = "Samples") +
    theme_bw() +
    theme(panel.border = element_blank(), axis.line = element_line(), panel.grid = element_blank()) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, max(filter_stats_long$Cell_Count) * 1.1))
  
  smart_save_plot(p_compare, "06_filtering_comparison", output_fig_dir, format = config$plot$format)
  
  # ========== 9. 细胞周期评分 ==========
  log_message("Calculating cell cycle scores...")
  
  if (config$data$species == "mouse") {
    s.genes <- cc.genes$s.genes
    g2m.genes <- cc.genes$g2m.genes
    Mm_s.genes <- human2mouse(s.genes)$mouseGene
    Mm_g2m.genes <- human2mouse(g2m.genes)$mouseGene
    
    seurat_obj_filtered <- CellCycleScoring(
      seurat_obj_filtered,
      s.features = Mm_s.genes,
      g2m.features = Mm_g2m.genes,
      set.ident = TRUE
    )
  } else {
    seurat_obj_filtered <- CellCycleScoring(
      seurat_obj_filtered,
      s.features = cc.genes$s.genes,
      g2m.features = cc.genes$g2m.genes,
      set.ident = TRUE
    )
  }
  
  # ========== 10. 保存处理后的对象 ==========
  log_message("Saving filtered Seurat object...")
  
  save_rds_with_backup(
    seurat_obj_filtered, 
    file.path(config$output$root, "seurat_obj.filtered.rds")
  )
  
  log_message("========== Data Loading and QC Completed ==========")
  
  return(seurat_obj_filtered)
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  seurat_obj_filtered <- run_data_loading_and_qc()
}


