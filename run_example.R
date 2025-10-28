# ========================================
# 示例运行脚本
# ========================================
# 
# 本脚本展示了如何使用单细胞分析流程
# 
# 使用方法：
# 1. 确保已修改 config.R 中的参数
# 2. 在R中运行: source("run_example.R")
# ========================================

# 设置工作目录（根据实际情况修改）
# setwd("/data/EdenSC/2025822kidney/ana1013/")

# ========================================
# 示例1: 运行完整分析流程
# ========================================

run_example_1 <- function() {
  cat("\n===========================================\n")
  cat("示例1: 运行完整分析流程\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 运行所有模块
  results <- run_full_analysis()
  
  # 查看结果
  cat("\n分析完成！结果保存在 results/ 目录下\n")
  
  # 返回结果
  return(results)
}

# ========================================
# 示例2: 只运行基础分析（快速模式）
# ========================================

run_example_2 <- function() {
  cat("\n===========================================\n")
  cat("示例2: 快速分析（QC + 聚类 + 注释）\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 只运行QC、聚类和注释
  results <- run_quick_analysis()
  
  return(results)
}

# ========================================
# 示例3: 分步运行各个模块
# ========================================

run_example_3 <- function() {
  cat("\n===========================================\n")
  cat("示例3: 分步运行各个模块\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 步骤1: QC
  cat("\n>>> 步骤1: 数据加载和质量控制\n")
  seurat_obj <- run_module("qc")
  
  # 步骤2: 聚类
  cat("\n>>> 步骤2: 降维聚类\n")
  seurat_obj <- run_module("clustering")
  
  # 步骤3: 注释
  cat("\n>>> 步骤3: 细胞类型注释\n")
  seurat_obj <- run_module("annotation")
  
  # 步骤4: PT分析（可选）
  cat("\n>>> 步骤4: PT细胞亚群分析\n")
  scPT <- run_module("pt")
  
  cat("\n所有步骤完成！\n")
  
  return(list(seurat_obj = seurat_obj, scPT = scPT))
}

# ========================================
# 示例4: 自定义运行（跳过耗时模块）
# ========================================

run_example_4 <- function() {
  cat("\n===========================================\n")
  cat("示例4: 跳过耗时的轨迹和CellChat分析\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 运行分析，但跳过轨迹和CellChat
  results <- run_full_analysis(
    skip_qc = FALSE,
    skip_clustering = FALSE,
    skip_annotation = FALSE,
    skip_pt_analysis = FALSE,
    skip_trajectory = TRUE,     # 跳过轨迹分析
    skip_cellchat = TRUE        # 跳过CellChat
  )
  
  return(results)
}

# ========================================
# 示例5: 从中间步骤继续运行
# ========================================

run_example_5 <- function() {
  cat("\n===========================================\n")
  cat("示例5: 从注释步骤开始继续运行\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 假设已经完成了QC和聚类，从注释开始
  results <- run_full_analysis(
    skip_qc = TRUE,             # 跳过QC
    skip_clustering = TRUE,     # 跳过聚类
    skip_annotation = FALSE,    # 运行注释
    skip_pt_analysis = FALSE,   # 运行PT分析
    skip_trajectory = FALSE,    # 运行轨迹分析
    skip_cellchat = FALSE       # 运行CellChat
  )
  
  return(results)
}

# ========================================
# 示例6: 只运行特定的轨迹分析方法
# ========================================

run_example_6 <- function() {
  cat("\n===========================================\n")
  cat("示例6: 自定义轨迹分析\n")
  cat("===========================================\n\n")
  
  source("config.R")
  source("utils.R")
  source("module_04_trajectory.R")
  
  # 加载PT对象
  scPT <- readRDS(file.path(CONFIG$base_dir, CONFIG$output$root, "scPT_annotated.rds"))
  
  # 只运行Monocle3和Slingshot
  trajectory_results <- run_trajectory_analysis(
    scPT,
    CONFIG,
    run_monocle2 = FALSE,   # 不运行Monocle2
    run_monocle3 = TRUE,    # 运行Monocle3
    run_slingshot = TRUE    # 运行Slingshot
  )
  
  return(trajectory_results)
}

# ========================================
# 示例7: 批量修改配置参数
# ========================================

run_example_7 <- function() {
  cat("\n===========================================\n")
  cat("示例7: 使用自定义配置\n")
  cat("===========================================\n\n")
  
  source("config.R")
  source("main.R")
  
  # 修改配置参数
  my_config <- CONFIG
  my_config$qc$max_mt <- 10          # 修改最大线粒体百分比
  my_config$clustering$resolution <- 1.0  # 修改聚类分辨率
  my_config$plot$format <- "png"     # 使用PNG格式
  
  # 使用自定义配置运行
  results <- run_full_analysis(config = my_config)
  
  return(results)
}

# ========================================
# 示例8: 读取已有结果并进行额外分析
# ========================================

run_example_8 <- function() {
  cat("\n===========================================\n")
  cat("示例8: 读取结果并进行额外分析\n")
  cat("===========================================\n\n")
  
  source("config.R")
  source("utils.R")
  library(Seurat)
  
  # 读取已保存的对象
  seurat_obj <- readRDS(file.path(CONFIG$base_dir, CONFIG$output$root, 
                                  "Kidney_seurat_obj.annotated.rds"))
  
  # 进行额外的分析
  cat(">>> 细胞数量统计:\n")
  print(table(seurat_obj$celltype))
  
  cat("\n>>> 各样本中各细胞类型的数量:\n")
  print(table(seurat_obj$celltype, seurat_obj$orig.ident))
  
  # 生成自定义图片
  library(ggplot2)
  p <- DimPlot(seurat_obj, group.by = "celltype", label = TRUE)
  
  output_dir <- file.path(CONFIG$base_dir, CONFIG$output$root, "extra_analysis")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  ggsave(filename = file.path(output_dir, "custom_umap.pdf"), 
         plot = p, width = 8, height = 6)
  
  cat("\n自定义分析完成！\n")
  
  return(seurat_obj)
}

# ========================================
# 主菜单
# ========================================

show_menu <- function() {
  cat("\n===========================================\n")
  cat("单细胞分析流程 - 示例菜单\n")
  cat("===========================================\n\n")
  
  cat("请选择运行示例：\n\n")
  cat("1. 运行完整分析流程（所有模块）\n")
  cat("2. 快速分析（QC + 聚类 + 注释）\n")
  cat("3. 分步运行各个模块\n")
  cat("4. 跳过耗时模块（轨迹和CellChat）\n")
  cat("5. 从中间步骤继续运行\n")
  cat("6. 只运行特定轨迹分析\n")
  cat("7. 使用自定义配置\n")
  cat("8. 读取结果进行额外分析\n\n")
  
  cat("使用方法：\n")
  cat("  results <- run_example_1()  # 运行示例1\n")
  cat("  results <- run_example_2()  # 运行示例2\n")
  cat("  ...\n\n")
  
  cat("或直接使用 main.R 中的函数：\n")
  cat("  source('main.R')\n")
  cat("  results <- run_full_analysis()\n\n")
}

# ========================================
# 默认运行
# ========================================

# 显示菜单
if (sys.nframe() == 0) {
  show_menu()
}

# 取消下面的注释来自动运行某个示例
# results <- run_example_1()
# results <- run_example_2()
# results <- run_example_4()  # 推荐：跳过耗时模块


