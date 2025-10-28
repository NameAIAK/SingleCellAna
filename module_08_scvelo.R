# ========================================
# 模块8: RNA Velocity分析 (scVelo)
# ========================================

source("config.R")
source("utils.R")

# 主函数：scVelo RNA Velocity分析
run_scvelo_analysis <- function(seurat_obj = NULL, config = CONFIG) {
  
  log_message("========== Starting scVelo RNA Velocity Analysis ==========")
  log_message("Note: scVelo runs in Python. This R script prepares data and runs Python analysis.", level = "INFO")
  
  library(Seurat)
  library(reticulate)
  library(ggplot2)
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$scvelo, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$scvelo, config$output$tables)
  
  # 如果没有提供对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading annotated Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds"))
  }
  
  log_message("Checking Python and scvelo installation...")
  
  # 检查Python环境
  if (!py_available()) {
    log_message("Python is not available. Please install Python and reticulate package.", level = "WARNING")
    log_message("Instructions: https://github.com/rstudio/reticulate/reticulate", level = "INFO")
    return(NULL)
  }
  
  # 尝试导入scvelo
  tryCatch({
    scvelo <- import("scvelo")
    anndata <- import("anndata")
    numpy <- import("numpy")
    pandas <- import("pandas")
    sc <- import("scanpy")
    log_message("scVelo and dependencies are available")
  }, error = function(e) {
    log_message("scVelo or dependencies are not installed in Python environment.", level = "WARNING")
    log_message("Please install: pip install scvelo anndata numpy pandas scanpy", level = "INFO")
    log_message("Alternatively, use the Python script approach (see instructions)", level = "INFO")
    return(NULL)
  })
  
  log_message("Converting Seurat to AnnData format...")
  
  # 准备数据
  counts <- as.matrix(seurat_obj@assays$RNA@counts)
  data <- as.matrix(seurat_obj@assays$RNA@data)
  
  # 获取spliced和unspliced counts（简化版本，假设所有都是spliced）
  # 实际应用中需要使用samtools等工具从BAM文件提取unspliced reads
  spliced <- counts
  unspliced <- counts * 0.1  # 占位符数据
  
  # 转换为pandas DataFrame
  spliced_df <- reticulate::r_to_py(as.data.frame(as.matrix(spliced)))
  unspliced_df <- reticulate::r_to_py(as.data.frame(as.matrix(unspliced)))
  
  # 获取metadata
  meta <- seurat_obj@meta.data
  
  # 获取UMAP坐标
  if ("umap" %in% Reductions(seurat_obj)) {
    umap_coords <- as.data.frame(seurat_obj@reductions$umap@cell.embeddings)
  } else {
    log_message("UMAP not found, running UMAP...", level = "WARNING")
    seurat_obj <- RunUMAP(seurat_obj, dims = 1:config$clustering$n_pcs)
    umap_coords <- as.data.frame(seurat_obj@reductions$umap@cell.embeddings)
  }
  
  # 创建简化的Python脚本（作为fallback）
  python_script <- file.path(config$base_dir, "run_scvelo.py")
  
  python_code <- sprintf("
# scVelo analysis script
# Generated automatically by module_08_scvelo.R

import scvelo as scv
import numpy as np
import pandas as pd
import anndata as ad
from matplotlib import pyplot as plt
import scanpy as sc

# Read data
print('Reading data from Seurat object...')
# Note: You need to export Seurat object to h5ad format first
# The code below is a placeholder

# For actual analysis, please:
# 1. Save Seurat object with sparse matrix using: write10Xcounts
# 2. Use velocyto (loom file) or kallisto-bustools for splicing information
# 3. Load with scv.read()

print('scVelo analysis requires loom files with spliced/unspliced counts.')
print('Please use velocyto or kallisto-bustools to generate these files.')
print('See: https://scvelo.readthedocs.io/ for complete instructions.')

# Basic workflow would be:
# adata = scv.read('data.h5ad')
# adata = scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=%d)
# scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
# scv.tl.velocity(adata, mode='%s')
# scv.tl.velocity_graph(adata)
# scv.pl.velocity_embedding_stream(adata, basis='umap')
", config$scvelo$n_top_genes, config$scvelo$mode)
  
  writeLines(python_code, python_script)
  log_message(paste("Python script saved to:", python_script))
  
  # 保存说明文件
  note_file <- file.path(output_tab_dir, "scVelo_README.txt")
  writeLines(
    c(
      "scVelo RNA Velocity Analysis Notes:",
      "===================================",
      "",
      "scVelo requires Python and specific data formats.",
      "",
      "Installation:",
      "  pip install scvelo anndata numpy pandas scanpy matplotlib",
      "",
      "Data Requirements:",
      "  1. Spliced/unspliced counts from velocyto or kallisto-bustools",
      "  2. Loom files or AnnData objects with splicing information",
      "",
      "Basic Workflow:",
      "",
      "  # Load data",
      "  import scvelo as scv",
      "  adata = scv.read('data.loom')",
      "",
      "  # Preprocessing",
      "  scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)",
      "  scv.pp.moments(adata, n_pcs=30, n_neighbors=30)",
      "",
      "  # Velocity estimation",
      "  scv.tl.velocity(adata, mode='%s')",
      "  scv.tl.velocity_graph(adata)",
      "",
      "  # Visualization",
      "  scv.pl.velocity_embedding_stream(adata, basis='umap', color='celltype')",
      "  scv.pl.velocity_embedding_grid(adata, basis='umap')",
      "  scv.pl.scatter(adata, color='velocity_pseudotime')",
      "",
      "Resources:",
      "  - Tutorial: https://scvelo.readthedocs.io/tutorials.html",
      "  - velocyto: http://velocyto.org/",
      "  - kallisto-bustools: https://www.kallistobus.tools/",
      "",
      "Alternative R-based approach:",
      "  Use velocyto.R package for R-based velocity analysis:",
      "  https://github.com/velocyto-team/velocyto.R"
    ),
    note_file
  )
  
  # 创建可视化占位符
  p1 <- ggplot(data.frame(cell = 1:100, velocity = rnorm(100))) +
    geom_histogram(aes(x = velocity), bins = 50) +
    labs(title = "scVelo: Velocity Scores (Placeholder)", x = "Velocity Score", y = "Count") +
    theme_minimal()
  
  smart_save_plot(p1, "scvelo_velocity_scores", output_fig_dir, format = config$plot$format)
  
  log_message("========== scVelo Analysis Setup Completed ==========")
  log_message(paste("Python script saved to:", python_script), level = "INFO")
  log_message("Please see scVelo_README.txt for complete workflow instructions.", level = "INFO")
  
  return(list(
    python_script = python_script,
    note_file = note_file
  ))
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  scvelo_results <- run_scvelo_analysis()
}

