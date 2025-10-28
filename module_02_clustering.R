# ========================================
# 模块2: 降维聚类和批次校正
# ========================================

source("config.R")
source("utils.R")

# 单个参数组合的聚类函数
run_single_clustering <- function(seurat_obj, 
                                  n_dims, 
                                  resolution, 
                                  use_harmony = TRUE,
                                  group_by = "orig.ident") {
  
  log_message(paste("Testing Dim =", n_dims, ", Resolution =", resolution))
  
  # 复制对象以避免修改原始对象
  obj <- seurat_obj
  
  # PCA聚类
  obj <- FindNeighbors(obj, reduction = "pca", dims = 1:n_dims)
  obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "pca", dims = 1:n_dims, verbose = FALSE)
  
  # 保存PCA聚类结果
  obj$seurat_clusters_pca <- obj$seurat_clusters
  n_clusters_pca <- length(unique(obj$seurat_clusters_pca))
  
  # Harmony批次校正
  if (use_harmony) {
    obj <- harmony::RunHarmony(obj, group.by.vars = group_by, verbose = FALSE)
    obj <- FindNeighbors(obj, dims = 1:n_dims, reduction = "harmony")
    obj <- FindClusters(obj, save.snn = TRUE, resolution = resolution, verbose = FALSE)
    obj <- RunUMAP(obj, dims = 1:n_dims, reduction = 'harmony', verbose = FALSE)
  }
  
  # 保存Harmony聚类结果
  obj$seurat_clusters_harmony <- obj$seurat_clusters
  n_clusters_harmony <- length(unique(obj$seurat_clusters_harmony))
  
  # 返回结果
  return(list(
    obj = obj,
    n_dims = n_dims,
    resolution = resolution,
    n_clusters_pca = n_clusters_pca,
    n_clusters_harmony = n_clusters_harmony
  ))
}

# 主函数：降维聚类（参数循环测试）
run_clustering <- function(seurat_obj = NULL, 
                          config = CONFIG,
                          test_params = TRUE) {
  
  log_message("========== Starting Clustering Analysis ==========")
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$clustering, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$clustering, config$output$tables)
  
  # 创建参数测试专用目录
  if (test_params) {
    param_test_dir <- file.path(output_fig_dir, "parameter_tests")
    dir.create(param_test_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # 如果没有提供seurat对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading filtered Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.filtered.rds"))
  }
  
  # ========== 1. 标准化和寻找高变基因 ==========
  log_message("Normalizing data and finding variable features...")
  
  seurat_obj <- NormalizeData(
    seurat_obj, 
    normalization.method = "LogNormalize", 
    scale.factor = 10000
  )
  
  seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures = config$clustering$n_features)
  
  # ========== 2. 数据标准化 ==========
  log_message("Scaling data...")
  
  seurat_obj <- ScaleData(
    seurat_obj, 
    vars.to.regress = config$clustering$vars_to_regress
  )
  
  # ========== 3. PCA降维 ==========
  log_message("Running PCA...")
  
  seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
  
  # Elbow plot
  p_elbow <- ElbowPlot(seurat_obj, ndims = 50)
  smart_save_plot(p_elbow, "01_elbow_plot", output_fig_dir, format = config$plot$format)
  
  # ========== 4. 参数测试循环 ==========
  if (test_params && !is.null(config$clustering$test_params)) {
    log_message("========== Testing multiple parameter combinations ==========")
    
    params_df <- config$clustering$test_params
    n_tests <- nrow(params_df)
    
    # 存储所有测试结果
    test_results <- list()
    summary_stats <- data.frame(
      Test_ID = integer(),
      Dim = integer(),
      Resolution = numeric(),
      N_Clusters_PCA = integer(),
      N_Clusters_Harmony = integer(),
      stringsAsFactors = FALSE
    )
    
    # 设置并行计算
    if (config$parallel$use_parallel) {
      setup_parallel(config$parallel$n_cores)
    }
    
    # 循环测试每个参数组合
    for (i in 1:n_tests) {
      n_dims <- params_df$Dim[i]
      resolution <- params_df$resolution[i]
      test_id <- paste0("Dim", n_dims, "_Res", resolution)
      
      log_message(paste("Testing", i, "of", n_tests, ":", test_id))
      
      # 运行聚类
      result <- run_single_clustering(
        seurat_obj = seurat_obj,
        n_dims = n_dims,
        resolution = resolution,
        use_harmony = resolution,
        group_by = config$harmony$group_by
      )
      
      # 保存到列表
      test_results[[test_id]] <- result
      
      # 记录统计信息
      summary_stats <- rbind(summary_stats, data.frame(
        Test_ID = i,
        Dim = n_dims,
        Resolution = resolution,
        N_Clusters_PCA = result$n_clusters_pca,
        N_Clusters_Harmony = result$n_clusters_harmony
      ))
      
      # 生成并保存UMAP图
      obj_temp <- result$obj
      
      # PCA UMAP
      p_pca <- DimPlot(obj_temp, group.by = "seurat_clusters_pca", label = TRUE) +
        ggtitle(paste0("PCA: Dim=", n_dims, ", Res=", resolution, 
                      " (", result$n_clusters_pca, " clusters)"))
      
      # Harmony UMAP
      p_harmony <- DimPlot(obj_temp, group.by = "seurat_clusters_harmony", label = TRUE) +
        ggtitle(paste0("Harmony: Dim=", n_dims, ", Res=", resolution,
                      " (", result$n_clusters_harmony, " clusters)"))
      
      # 样本分布
      p_sample <- DimPlot(obj_temp, group.by = 'orig.ident') +
        ggtitle(paste0("Samples: Dim=", n_dims, ", Res=", resolution))
      
      # 组合图
      p_combined <- (p_pca | p_sample) / p_harmony
      
      # 保存
      filename <- paste0(sprintf("%02d", i), "_", test_id)
      smart_save_plot(p_combined, filename, param_test_dir,
                     base_width = 12, base_height = 12, format = config$plot$format)
      
      # 保存RDS对象
      rds_filename <- file.path(param_test_dir, paste0(filename, ".rds"))
    #   saveRDS(result$obj, rds_filename)
      
      log_message(paste("Saved:", test_id, "- PCA:", result$n_clusters_pca, 
                       "clusters, Harmony:", result$n_clusters_harmony, "clusters"))
    }
    
    # 保存统计摘要
    save_table(summary_stats, "parameter_test_summary", output_tab_dir, format = "xlsx")
    write.csv(summary_stats, file.path(output_tab_dir, "parameter_test_summary.csv"), row.names = FALSE)
    
    # 生成对比图
    log_message("Generating comparison plots...")
    
    # Cluster数量对比图
    library(ggplot2)
    library(tidyr)
    
    stats_long <- summary_stats %>%
      pivot_longer(cols = c(N_Clusters_PCA, N_Clusters_Harmony),
                  names_to = "Method",
                  values_to = "N_Clusters") %>%
      mutate(Method = gsub("N_Clusters_", "", Method))
    
    p_comparison <- ggplot(stats_long, aes(x = factor(Test_ID), y = N_Clusters, 
                                           fill = Method, group = Method)) +
      geom_bar(stat = "identity", position = "dodge") +
      geom_text(aes(label = N_Clusters), position = position_dodge(0.9), 
               vjust = -0.3, size = 3) +
      labs(title = "Number of Clusters by Parameter Combination",
           x = "Test ID (see summary table for parameters)",
           y = "Number of Clusters") +
      theme_bw() +
      scale_fill_manual(values = c("PCA" = "#E41A1C", "Harmony" = "#377EB8"))
    
    smart_save_plot(p_comparison, "02_cluster_comparison", output_fig_dir,
                   base_width = 12, base_height = 6, format = config$plot$format)
    
    # Resolution vs Clusters散点图
    p_scatter <- ggplot(summary_stats, aes(x = Resolution)) +
      geom_point(aes(y = N_Clusters_PCA, color = "PCA"), size = 3) +
      geom_line(aes(y = N_Clusters_PCA, color = "PCA", group = Dim, linetype = factor(Dim))) +
      geom_point(aes(y = N_Clusters_Harmony, color = "Harmony"), size = 3) +
      geom_line(aes(y = N_Clusters_Harmony, color = "Harmony", group = Dim, linetype = factor(Dim))) +
      labs(title = "Clusters vs Resolution by Dimension",
           x = "Resolution",
           y = "Number of Clusters",
           linetype = "Dimensions",
           color = "Method") +
      theme_bw() +
      scale_color_manual(values = c("PCA" = "#E41A1C", "Harmony" = "#377EB8"))
    
    smart_save_plot(p_scatter, "03_resolution_vs_clusters", output_fig_dir,
                   base_width = 10, base_height = 6, format = config$plot$format)
    
    # 打印摘要
    cat("\n========== Parameter Testing Summary ==========\n")
    print(summary_stats)
    cat("\nBest parameters (most clusters with Harmony):\n")
    best_idx <- which.max(summary_stats$N_Clusters_Harmony)
    print(summary_stats[best_idx, ])
    
    # 使用最优参数进行最终聚类
    log_message("Using optimal parameters for final clustering...")
    best_dim <- summary_stats$Dim[best_idx]
    best_res <- summary_stats$Resolution[best_idx]
    best_test_id <- paste0("Dim", best_dim, "_Res", best_res)
    
    seurat_obj <- test_results[[best_test_id]]$obj
    seurat_obj$seurat_clusters <- seurat_obj$seurat_clusters_harmony
    
    log_message(paste("Final parameters: Dim =", best_dim, ", Resolution =", best_res))
    
  } else {
    # ========== 使用默认参数进行单次聚类 ==========
    log_message("Using default parameters for clustering...")
    
    n_dims <- config$clustering$n_pcs
    resolution <- config$clustering$resolution
    
    result <- run_single_clustering(
      seurat_obj = seurat_obj,
      n_dims = n_dims,
      resolution = resolution,
      use_harmony = config$harmony$use_harmony,
      group_by = config$harmony$group_by
    )
    
    seurat_obj <- result$obj
    seurat_obj$seurat_clusters <- seurat_obj$seurat_clusters_harmony
    
    # 可视化
    p1 <- DimPlot(seurat_obj, group.by = "seurat_clusters_pca", label = TRUE) + 
      ggtitle(paste0("PCA Clusters (", result$n_clusters_pca, " clusters)"))
    smart_save_plot(p1, "02_umap_clusters_pca", output_fig_dir, format = config$plot$format)
    
    p2 <- DimPlot(seurat_obj, group.by = 'orig.ident') + 
      ggtitle("Samples")
    smart_save_plot(p2, "03_umap_samples", output_fig_dir, format = config$plot$format)
    
    p3 <- DimPlot(seurat_obj, group.by = 'seurat_clusters_harmony', label = TRUE) + 
      ggtitle(paste0("Harmony Clusters (", result$n_clusters_harmony, " clusters)"))
    smart_save_plot(p3, "04_umap_clusters_harmony", output_fig_dir, format = config$plot$format)
    
    # 并排比较
    p_combined <- (p1 + p2) / p3
    smart_save_plot(p_combined, "05_umap_comparison", output_fig_dir, 
                    base_width = 12, base_height = 12, format = config$plot$format)
  }
  
  # ========== 5. 确认QC指标 ==========
  log_message("Checking QC metrics after clustering...")
  
  qc_plots_final <- VlnPlot(
    seurat_obj, 
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
    ncol = 3, 
    group.by = "orig.ident"
  ) & theme(plot.title = element_text(size = 10))
  
  smart_save_plot(qc_plots_final, "06_qc_violin_final", output_fig_dir, 
                  base_width = 12, base_height = 6, format = config$plot$format)
  
  # ========== 6. 寻找所有marker基因 ==========
  log_message("Finding marker genes for all clusters...")
  
  if (config$parallel$use_parallel) {
    setup_parallel(config$parallel$n_cores)
  }
  
  Idents(seurat_obj) <- "seurat_clusters"
  seurat_obj.markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)
  
  log_message(paste("Found", nrow(seurat_obj.markers), "marker genes"))
  
  # 保存marker基因
  save_table(seurat_obj.markers, "all_markers", output_tab_dir, format = "xlsx")
  
  # Top marker基因热图
  top10 <- seurat_obj.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup()
  
  if (nrow(top10) > 0) {
    p_heatmap <- DoHeatmap(seurat_obj, features = unique(top10$gene)) +
      scale_fill_gradientn(colors = c("navy", "white", "red"))
    
    # 根据基因数量调整高度
    height <- max(8, nrow(top10) * 0.2)
    smart_save_plot(p_heatmap, "07_top_markers_heatmap", output_fig_dir, 
                    base_width = 12, base_height = height, format = config$plot$format)
  }
  
  # ========== 7. 保存结果 ==========
  log_message("Saving clustered Seurat object...")
  
  save_rds_with_backup(
    seurat_obj, 
    file.path(config$base_dir, config$output$root, "seurat_obj.harmony.rds")
  )
  
  log_message("========== Clustering Analysis Completed ==========")
  
  return(seurat_obj)
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  seurat_obj <- run_clustering()
}
