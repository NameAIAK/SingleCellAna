# ========================================
# 模块9: CNV分析 (inferCNV)
# ========================================

source("config.R")
source("utils.R")

# 主函数：CNV分析
run_fastcnv_analysis <- function(seurat_obj = NULL, config = CONFIG) {
  
  log_message("========== Starting CNV Analysis (inferCNV) ==========")
  
  if (!requireNamespace("infercnv", quietly = TRUE)) {
    stop("infercnv package is required but not installed. Please install: BiocManager::install('infercnv')")
  }
  
  library(infercnv)
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$fastcnv, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$fastcnv, config$output$tables)
  
  # 如果没有提供对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading annotated Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds"))
  }
  
  # 检查是否有细胞类型注释
  if (!"celltype" %in% colnames(seurat_obj@meta.data)) {
    log_message("No celltype annotation found. Running without cell type grouping.", level = "WARNING")
    # 使用seurat_clusters作为备用
    if (!"seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
      stop("No cell grouping information found. Please run annotation or clustering first.")
    }
    seurat_obj$celltype <- seurat_obj$seurat_clusters
  }
  
  log_message("Preparing data for inferCNV...")
  
  # 提取表达矩阵
  expr_matrix <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")
  
  # 创建注释数据框
  gene_order_file <- file.path(output_tab_dir, "gene_order_file.txt")
  gene_annotation <- data.frame(
    gene = rownames(expr_matrix),
    chr = "unknown",
    start = 1:nrow(expr_matrix)
  )
  
  # 尝试从基因名推断染色体位置（小鼠示例）
  if (config$data$species == "mouse") {
    gene_annotation <- annotate_mouse_genes(gene_annotation)
  } else if (config$data$species == "human") {
    gene_annotation <- annotate_human_genes(gene_annotation)
  }
  
  # 保存基因顺序文件
  write.table(gene_annotation, gene_order_file, 
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  
  # 创建细胞注释文件
  cell_annotation_file <- file.path(output_tab_dir, "cell_annotation_file.txt")
  cell_annotation <- data.frame(
    cell = colnames(seurat_obj),
    cell_type = seurat_obj$celltype
  )
  write.table(cell_annotation, cell_annotation_file, 
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  
  # 选择参考细胞类型（正常细胞，作为对照）
  if (is.null(config$fastcnv$reference_celltypes)) {
    # 自动选择最常见的非恶性细胞类型作为参考
    log_message("No reference cell types specified, auto-selecting...")
    cell_type_counts <- table(seurat_obj$celltype)
    # 优先选择免疫细胞或基质细胞作为参考
    immune_related <- grep("Macro|T|B|NK|Neutro|immune|Immune", names(cell_type_counts), 
                          ignore.case = TRUE, value = TRUE)
    if (length(immune_related) > 0) {
      reference_celltypes <- immune_related[1:min(2, length(immune_related))]
    } else {
      # 选择最多的细胞类型
      reference_celltypes <- names(sort(cell_type_counts, decreasing = TRUE))[1:min(2, length(cell_type_counts))]
    }
    log_message(paste("Selected reference cell types:", paste(reference_celltypes, collapse = ", ")))
  } else {
    reference_celltypes <- config$fastcnv$reference_celltypes
  }
  
  # 准备输出目录
  cnv_output_dir <- file.path(output_tab_dir, "infercnv_output")
  dir.create(cnv_output_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_message("Running inferCNV analysis...")
  
  tryCatch({
    # 运行inferCNV
    infercnv_obj <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = expr_matrix,
      annotations_file = cell_annotation_file,
      delim = "\t",
      gene_order_file = gene_order_file,
      ref_group_names = reference_celltypes
    )
    
    # 运行分析
    infercnv_obj <- infercnv::run(
      infercnv_obj,
      cutoff = config$fastcnv$cutoff,
      out_dir = cnv_output_dir,
      cluster_by_groups = config$fastcnv$cluster_by_groups,
      denoise = config$fastcnv$denoise,
      HMM = config$fastcnv$use_hmm,
      num_threads = config$parallel$n_cores
    )
    
    log_message("inferCNV analysis completed successfully.")
    
  }, error = function(e) {
    log_message(paste("Error in inferCNV analysis:", e$message), level = "ERROR")
    return(NULL)
  })
  
  # 如果inferCNV输出存在，读取并可视化结果
  cnv_file <- file.path(cnv_output_dir, "infercnv.observations.txt")
  
  if (file.exists(cnv_file)) {
    log_message("Creating CNV visualizations...")
    
    # 读取CNV矩阵
    cnv_matrix <- read.table(cnv_file, header = TRUE, row.names = 1, sep = "\t")
    
    # 计算每个细胞的CNV评分
    cell_cnv_scores <- calc_cnv_score(cnv_matrix, seurat_obj)
    
    # 将CNV评分添加到Seurat对象
    seurat_obj$CNV_score <- cell_cnv_scores
    
    # CNV评分分布图
    p1 <- ggplot(data.frame(CNV_score = cell_cnv_scores), aes(x = CNV_score)) +
      geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
      labs(x = "CNV Score", y = "Number of Cells", 
           title = "CNV Score Distribution") +
      theme_minimal() +
      geom_vline(xintercept = config$fastcnv$cnv_threshold, 
                 linetype = "dashed", color = "red", size = 1) +
      annotate("text", x = config$fastcnv$cnv_threshold, 
               y = max(table(cut(cell_cnv_scores, breaks = 50))),
               label = paste("Threshold =", config$fastcnv$cnv_threshold),
               hjust = -0.1, color = "red")
    
    smart_save_plot(p1, "cnv_score_distribution", output_fig_dir, format = config$plot$format)
    
    # CNV评分UMAP图
    if ("umap" %in% names(seurat_obj@reductions)) {
      p2 <- FeaturePlot(seurat_obj, features = "CNV_score", reduction = "umap", 
                       cols = c("lightgrey", "red")) +
        ggtitle("CNV Score on UMAP")
      smart_save_plot(p2, "cnv_score_umap", output_fig_dir, format = config$plot$format)
    }
    
    # CNV评分按细胞类型分组
    p3 <- VlnPlot(seurat_obj, features = "CNV_score", group.by = "celltype", 
                  pt.size = 0) +
      NoLegend() +
      RotatedAxis() +
      ggtitle("CNV Score by Cell Type")
    smart_save_plot(p3, "cnv_score_by_celltype", output_fig_dir, 
                   format = config$plot$format, width = 12, height = 6)
    
    # 识别恶性细胞
    malignant_cells <- cell_cnv_scores > config$fastcnv$cnv_threshold
    seurat_obj$is_malignant <- malignant_cells
    
    log_message(paste("Identified", sum(malignant_cells), "potential malignant cells"))
    
    # 恶性细胞UMAP图
    if ("umap" %in% names(seurat_obj@reductions)) {
      p4 <- DimPlot(seurat_obj, reduction = "umap", group.by = "is_malignant",
                   cols = c("lightgrey", "red")) +
        ggtitle("Predicted Malignant Cells")
      smart_save_plot(p4, "malignant_cells_umap", output_fig_dir, format = config$plot$format)
    }
    
    # 恶性细胞比例统计表
    malignant_stats <- data.frame(
      CellType = seurat_obj$celltype,
      IsMalignant = seurat_obj$is_malignant
    ) %>%
      group_by(CellType) %>%
      summarise(
        TotalCells = n(),
        MalignantCells = sum(IsMalignant),
        MalignantPercentage = round(100 * sum(IsMalignant) / n(), 2),
        .groups = "drop"
      ) %>%
      arrange(desc(MalignantPercentage))
    
    save_table(malignant_stats, "malignant_cell_statistics", output_tab_dir, format = "xlsx")
    
    # 保存CNV评分
    cnv_score_df <- data.frame(
      Cell = colnames(seurat_obj),
      CNV_Score = cell_cnv_scores,
      Is_Malignant = malignant_cells,
      CellType = seurat_obj$celltype
    )
    
    save_table(cnv_score_df, "cnv_scores_all_cells", output_tab_dir, format = "xlsx")
    
  } else {
    log_message("CNV output file not found. Visualization skipped.", level = "WARNING")
  }
  
  # 保存更新后的Seurat对象（如果CNV分析成功）
  if ("CNV_score" %in% colnames(seurat_obj@meta.data)) {
    save_rds_with_backup(seurat_obj, 
                        file.path(config$base_dir, config$output$root, 
                                 "seurat_obj.with_cnv.rds"))
  }
  
  log_message("========== CNV Analysis Completed ==========")
  
  return(list(
    seurat_obj = seurat_obj,
    cnv_output_dir = cnv_output_dir
  ))
}

# 辅助函数：计算CNV评分
calc_cnv_score <- function(cnv_matrix, seurat_obj) {
  # CNV评分定义为拷贝数变异的绝对值的总和
  cnv_scores <- apply(cnv_matrix, 2, function(x) {
    # 计算与1的偏差（1代表正常的两个拷贝）
    abs_deviations <- abs(x - 1)
    return(sum(abs_deviations, na.rm = TRUE))
  })
  
  # 标准化到0-1范围
  if (max(cnv_scores) > 0) {
    cnv_scores <- cnv_scores / max(cnv_scores)
  }
  
  # 确保顺序匹配
  cnv_scores <- cnv_scores[colnames(seurat_obj)]
  
  return(cnv_scores)
}

# 辅助函数：注释小鼠基因的染色体位置
annotate_mouse_genes <- function(gene_annotation) {
  # 这是一个简化版本，实际应使用biomaRt或org.Mm.eg.db
  # 这里提供一个基本的示例
  tryCatch({
    if (requireNamespace("biomaRt", quietly = TRUE)) {
      library(biomaRt)
      mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
      
      attributes <- c("external_gene_name", "chromosome_name", "start_position")
      filters <- "external_gene_name"
      
      annotation <- getBM(attributes = attributes, 
                         filters = filters, 
                         values = gene_annotation$gene,
                         mart = mart)
      
      # 合并注释
      gene_annotation <- merge(gene_annotation, 
                              annotation, 
                              by.x = "gene", 
                              by.y = "external_gene_name",
                              all.x = TRUE)
      
      # 重命名列
      gene_annotation$chr <- gene_annotation$chromosome_name
      gene_annotation$start <- gene_annotation$start_position
      
      # 移除临时列
      gene_annotation <- gene_annotation[, c("gene", "chr", "start")]
    }
  }, error = function(e) {
    log_message("Could not annotate genes with chromosome info. Using default.", level = "WARNING")
  })
  
  return(gene_annotation)
}

# 辅助函数：注释人类基因的染色体位置
annotate_human_genes <- function(gene_annotation) {
  # 类似于小鼠版本，使用人类数据库
  tryCatch({
    if (requireNamespace("biomaRt", quietly = TRUE)) {
      library(biomaRt)
      mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
      
      attributes <- c("external_gene_name", "chromosome_name", "start_position")
      filters <- "external_gene_name"
      
      annotation <- getBM(attributes = attributes, 
                         filters = filters, 
                         values = gene_annotation$gene,
                         mart = mart)
      
      # 合并注释
      gene_annotation <- merge(gene_annotation, 
                              annotation, 
                              by.x = "gene", 
                              by.y = "external_gene_name",
                              all.x = TRUE)
      
      # 重命名列
      gene_annotation$chr <- gene_annotation$chromosome_name
      gene_annotation$start <- gene_annotation$start_position
      
      # 移除临时列
      gene_annotation <- gene_annotation[, c("gene", "chr", "start")]
    }
  }, error = function(e) {
    log_message("Could not annotate genes with chromosome info. Using default.", level = "WARNING")
  })
  
  return(gene_annotation)
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  fastcnv_results <- run_fastcnv_analysis()
}

