# ========================================
# 聚类参数测试示例
# ========================================

# 这个脚本展示如何使用聚类参数测试功能

# ========================================
# 示例1：完整流程（自动参数测试）
# ========================================

run_example_1 <- function() {
  cat("\n===========================================\n")
  cat("示例1: 运行完整流程并自动测试参数\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 运行完整分析，默认启用参数测试
  results <- run_full_analysis()
  
  # 查看结果
  cat("\n分析完成！\n")
  cat("查看参数测试结果：results/02_Clustering/figures/parameter_tests/\n")
  cat("查看参数摘要：results/02_Clustering/tables/parameter_test_summary.xlsx\n")
  
  return(results)
}

# ========================================
# 示例2：只运行聚类模块并测试参数
# ========================================

run_example_2 <- function() {
  cat("\n===========================================\n")
  cat("示例2: 只测试聚类参数\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 假设已完成QC
  # 只运行聚类模块
  obj <- run_module("clustering", test_params = TRUE)
  
  cat("\n聚类完成！\n")
  cat("查看参数测试结果：results/02_Clustering/figures/parameter_tests/\n")
  
  return(obj)
}

# ========================================
# 示例3：禁用参数测试（使用默认参数）
# ========================================

run_example_3 <- function() {
  cat("\n===========================================\n")
  cat("示例3: 禁用参数测试，使用默认参数\n")
  cat("===========================================\n\n")
  
  source("main.R")
  
  # 只使用config.R中的默认参数
  results <- run_full_analysis(test_clustering_params = FALSE)
  
  cat("\n分析完成！使用了默认参数。\n")
  
  return(results)
}

# ========================================
# 示例4：查看参数测试摘要
# ========================================

run_example_4 <- function() {
  cat("\n===========================================\n")
  cat("示例4: 查看参数测试摘要\n")
  cat("===========================================\n\n")
  
  # 读取摘要文件
  summary_file <- "results/02_Clustering/tables/parameter_test_summary.csv"
  
  if (file.exists(summary_file)) {
    summary <- read.csv(summary_file)
    
    cat("\n参数测试摘要：\n")
    print(summary)
    
    cat("\n最优参数（Harmony clusters最多）：\n")
    best_idx <- which.max(summary$N_Clusters_Harmony)
    print(summary[best_idx, ])
    
    cat("\n参数组合对比：\n")
    cat(sprintf("%-8s %-12s %-15s %-15s\n", "Test_ID", "Parameters", "PCA_Clusters", "Harmony_Clusters"))
    cat(strrep("-", 60), "\n")
    for (i in 1:nrow(summary)) {
      params <- sprintf("D%d_R%.1f", summary$Dim[i], summary$Resolution[i])
      cat(sprintf("%-8d %-12s %-15d %-15d\n", 
                 summary$Test_ID[i], 
                 params,
                 summary$N_Clusters_PCA[i],
                 summary$N_Clusters_Harmony[i]))
    }
    
  } else {
    cat("摘要文件不存在。请先运行参数测试。\n")
  }
}

# ========================================
# 示例5：手动选择特定参数结果
# ========================================

run_example_5 <- function(test_id = "05_Dim15_Res0.8") {
  cat("\n===========================================\n")
  cat("示例5: 手动选择特定参数结果\n")
  cat("===========================================\n\n")
  
  # 读取特定测试的结果
  rds_file <- paste0("results/02_Clustering/figures/parameter_tests/", test_id, ".rds")
  
  if (file.exists(rds_file)) {
    cat("读取文件:", rds_file, "\n")
    seurat_obj <- readRDS(rds_file)
    
    # 使用Harmony结果
    seurat_obj$seurat_clusters <- seurat_obj$seurat_clusters_harmony
    
    # 保存为最终结果
    output_file <- "results/Kidney_seurat_obj.harmony.rds"
    saveRDS(seurat_obj, output_file)
    
    cat("\n已设置", test_id, "为最终结果\n")
    cat("保存到:", output_file, "\n")
    cat("现在可以继续运行后续分析\n")
    
    return(seurat_obj)
  } else {
    cat("文件不存在:", rds_file, "\n")
    cat("请检查test_id是否正确\n")
    return(NULL)
  }
}

# ========================================
# 示例6：可视化参数测试结果
# ========================================

run_example_6 <- function() {
  cat("\n===========================================\n")
  cat("示例6: 可视化参数测试结果\n")
  cat("===========================================\n\n")
  
  library(ggplot2)
  
  # 读取摘要
  summary_file <- "results/02_Clustering/tables/parameter_test_summary.csv"
  
  if (!file.exists(summary_file)) {
    cat("摘要文件不存在。请先运行参数测试。\n")
    return(NULL)
  }
  
  summary <- read.csv(summary_file)
  
  # 创建可视化
  
  # 1. Cluster数量对比
  p1 <- ggplot(summary, aes(x = factor(Test_ID))) +
    geom_point(aes(y = N_Clusters_PCA, color = "PCA"), size = 3) +
    geom_point(aes(y = N_Clusters_Harmony, color = "Harmony"), size = 3) +
    geom_line(aes(y = N_Clusters_PCA, group = 1, color = "PCA")) +
    geom_line(aes(y = N_Clusters_Harmony, group = 1, color = "Harmony")) +
    labs(title = "Cluster Count by Test ID",
         x = "Test ID",
         y = "Number of Clusters") +
    theme_bw() +
    scale_color_manual(values = c("PCA" = "#E41A1C", "Harmony" = "#377EB8"))
  
  print(p1)
  
  # 2. Resolution效果
  p2 <- ggplot(summary, aes(x = Resolution, y = N_Clusters_Harmony, color = factor(Dim))) +
    geom_point(size = 3) +
    geom_line(aes(group = Dim)) +
    labs(title = "Effect of Resolution on Cluster Count",
         x = "Resolution",
         y = "Number of Clusters (Harmony)",
         color = "Dimensions") +
    theme_bw()
  
  print(p2)
  
  # 3. 维度效果
  p3 <- ggplot(summary, aes(x = factor(Dim), y = N_Clusters_Harmony)) +
    geom_boxplot(fill = "lightblue") +
    geom_jitter(width = 0.2, alpha = 0.5) +
    labs(title = "Effect of Dimensions on Cluster Count",
         x = "Number of Dimensions",
         y = "Number of Clusters (Harmony)") +
    theme_bw()
  
  print(p3)
  
  return(list(p1 = p1, p2 = p2, p3 = p3))
}

# ========================================
# 示例7：自定义参数组合测试
# ========================================

run_example_7 <- function() {
  cat("\n===========================================\n")
  cat("示例7: 使用自定义参数组合\n")
  cat("===========================================\n\n")
  
  # 创建自定义配置
  source("config.R")
  
  # 修改测试参数
  custom_config <- CONFIG
  custom_config$clustering$test_params <- data.frame(
    Dim = c(15, 20, 25),
    resolution = c(0.6, 0.8, 1.0)
  )
  
  cat("使用自定义参数组合：\n")
  print(custom_config$clustering$test_params)
  
  # 运行聚类
  source("main.R")
  obj <- run_module("clustering", config = custom_config, test_params = TRUE)
  
  cat("\n测试完成！\n")
  
  return(obj)
}

# ========================================
# 主菜单
# ========================================

show_menu <- function() {
  cat("\n===========================================\n")
  cat("聚类参数测试示例菜单\n")
  cat("===========================================\n\n")
  
  cat("可用示例：\n\n")
  cat("1. run_example_1() - 运行完整流程并自动测试参数\n")
  cat("2. run_example_2() - 只测试聚类参数\n")
  cat("3. run_example_3() - 禁用参数测试，使用默认参数\n")
  cat("4. run_example_4() - 查看参数测试摘要\n")
  cat("5. run_example_5() - 手动选择特定参数结果\n")
  cat("6. run_example_6() - 可视化参数测试结果\n")
  cat("7. run_example_7() - 使用自定义参数组合\n\n")
  
  cat("详细文档请查看：CLUSTERING_PARAMS_GUIDE.md\n\n")
}

# ========================================
# 快速开始
# ========================================

quick_start <- function() {
  cat("\n===========================================\n")
  cat("快速开始 - 聚类参数测试\n")
  cat("===========================================\n\n")
  
  cat("步骤1: 配置参数（编辑config.R）\n")
  cat("  clustering = list(\n")
  cat("    test_params = data.frame(\n")
  cat("      Dim = c(10, 15, 20),\n")
  cat("      resolution = c(0.5, 0.8, 1.0)\n")
  cat("    )\n")
  cat("  )\n\n")
  
  cat("步骤2: 运行参数测试\n")
  cat("  source('main.R')\n")
  cat("  obj <- run_module('clustering', test_params = TRUE)\n\n")
  
  cat("步骤3: 查看结果\n")
  cat("  # 查看摘要表格\n")
  cat("  summary <- read.csv('results/02_Clustering/tables/parameter_test_summary.csv')\n")
  cat("  print(summary)\n\n")
  
  cat("  # 查看可视化结果\n")
  cat("  # 打开: results/02_Clustering/figures/parameter_tests/\n\n")
  
  cat("步骤4: (可选) 手动选择其他参数\n")
  cat("  obj <- readRDS('results/02_Clustering/figures/parameter_tests/05_Dim15_Res0.8.rds')\n")
  cat("  obj$seurat_clusters <- obj$seurat_clusters_harmony\n")
  cat("  saveRDS(obj, 'results/Kidney_seurat_obj.harmony.rds')\n\n")
}

# 默认显示菜单
if (sys.nframe() == 0) {
  show_menu()
  quick_start()
}


