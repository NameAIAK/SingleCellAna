# ========================================
# 模块5: 细胞通讯分析 (CellChat)
# ========================================

source("config.R")
source("utils.R")

# 单个样本CellChat分析
run_cellchat_single_sample <- function(seurat_obj, sample_name, config, output_dir) {
  
  log_message(paste("Running CellChat for sample:", sample_name))
  
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    stop("CellChat package is required but not installed.")
  }
  
  library(CellChat)
  options(stringsAsFactors = FALSE)
  
  # 准备数据
  data.input <- seurat_obj@assays$RNA@data
  meta <- seurat_obj@meta.data
  
  # 创建CellChat对象
  cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
  cellchat <- addMeta(cellchat, meta = meta)
  cellchat <- setIdent(cellchat, ident.use = "celltype")
  
  groupSize <- as.numeric(table(cellchat@idents))
  
  # 设置数据库
  if (config$cellchat$species == "mouse") {
    CellChatDB <- CellChatDB.mouse
  } else {
    CellChatDB <- CellChatDB.human
  }
  
  # 使用指定的数据库子集
  CellChatDB.use <- subsetDB(CellChatDB, search = config$cellchat$database)
  cellchat@DB <- CellChatDB.use
  
  # 预处理
  cellchat <- subsetData(cellchat)
  
  if (config$parallel$use_parallel) {
    future::plan("multisession", workers = min(10, config$parallel$n_cores))
  }
  
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  if (config$cellchat$species == "mouse") {
    cellchat <- projectData(cellchat, PPI.mouse)
  } else {
    cellchat <- projectData(cellchat, PPI.human)
  }
  
  # 推断细胞通讯网络
  cellchat <- computeCommunProb(cellchat, raw.use = FALSE)
  cellchat <- filterCommunication(cellchat, min.cells = config$cellchat$min_cells)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  
  # 计算网络中心性
  cellchat <- netAnalysis_computeCentrality(cellchat)
  
  # 保存对象
  save_file <- file.path(output_dir, paste0(sample_name, "_cellchat.RData"))
  save(cellchat, file = save_file)
  log_message(paste("Saved CellChat object:", save_file))
  
  return(cellchat)
}

# 比较多个样本的CellChat结果
compare_cellchat_samples <- function(cellchat_list, sample_names, config, output_fig_dir, output_tab_dir) {
  
  log_message("Comparing CellChat results across samples...")
  
  library(CellChat)
  
  # 合并CellChat对象
  cellchat_merged <- mergeCellChat(cellchat_list, add.names = sample_names, cell.prefix = TRUE)
  
  # ========== 1. 比较交互总数和强度 ==========
  log_message("Comparing interaction counts and strengths...")
  
  pdf(file = file.path(output_fig_dir, "01_interaction_comparison.pdf"), 
      width = 8, height = 8)
  par(mfrow = c(1, 1), xpd = TRUE)
  
  # 交互数量
  compareInteractions(cellchat_merged, show.legend = FALSE, group = 1:length(sample_names), 
                     size.text = 20)
  
  # 交互强度
  compareInteractions(cellchat_merged, show.legend = FALSE, group = 1:length(sample_names), 
                     measure = "weight", size.text = 20)
  
  dev.off()
  
  # ========== 2. 细胞群之间的交互差异 ==========
  log_message("Visualizing interaction differences between cell types...")
  
  pdf(file = file.path(output_fig_dir, "02_interaction_difference_circle.pdf"), 
      width = 12, height = 6)
  par(mfrow = c(1, 2), xpd = TRUE)
  
  # 交互数量差异
  netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, comparison = 1:length(sample_names))
  
  # 交互强度差异
  netVisual_diffInteraction(cellchat_merged, weight.scale = TRUE, measure = "weight", 
                           comparison = 1:length(sample_names))
  
  dev.off()
  
  # ========== 3. Bubble plot ==========
  log_message("Creating bubble plots...")
  
  pdf(file = file.path(output_fig_dir, "03_interaction_bubble.pdf"), 
      width = 20, height = 10)
  
  p <- netVisual_bubble(cellchat_merged, 
                       comparison = 1:length(sample_names), 
                       angle.x = 45, 
                       font.size = 12) +
    theme(legend.title = element_text(size = 12), 
          legend.text = element_text(size = 10))
  
  print(p)
  dev.off()
  
  # ========== 4. 保存通讯网络信息 ==========
  log_message("Extracting communication network...")
  
  cellchat_net <- subsetCommunication(cellchat_merged)
  save_table(cellchat_net, "cellchat_communication_network", output_tab_dir, format = "xlsx")
  
  # ========== 5. 信号通路分析 ==========
  log_message("Analyzing signaling pathways...")
  
  # 获取所有显著的信号通路
  pathways <- cellchat_merged@netP[[1]]$pathways
  
  if (length(pathways) > 0) {
    # 选择前10个通路进行可视化
    top_pathways <- head(pathways, 10)
    
    for (pathway in top_pathways) {
      tryCatch({
        pdf(file = file.path(output_fig_dir, paste0("pathway_", pathway, "_circle.pdf")), 
            width = 10, height = 5)
        par(mfrow = c(1, 2))
        
        for (i in 1:length(sample_names)) {
          netVisual_aggregate(cellchat_list[[i]], 
                            signaling = pathway, 
                            layout = "circle",
                            vertex.label.cex = 0.8)
          title(main = paste(sample_names[i], "-", pathway))
        }
        
        dev.off()
      }, error = function(e) {
        log_message(paste("Error plotting pathway", pathway, ":", e$message), level = "WARNING")
      })
    }
  }
  
  # ========== 6. 保存合并对象 ==========
  log_message("Saving merged CellChat object...")
  
  save_rds_with_backup(
    cellchat_merged,
    file.path(config$base_dir, config$output$root, config$output$cellchat, "cellchat_merged.rds")
  )
  
  return(cellchat_merged)
}

# 主函数：CellChat分析
run_cellchat_analysis <- function(seurat_obj = NULL, config = CONFIG) {
  
  log_message("========== Starting CellChat Analysis ==========")
  
  # 创建输出目录
  output_fig_dir <- file.path(config$base_dir, config$output$root, config$output$cellchat, config$output$figures)
  output_tab_dir <- file.path(config$base_dir, config$output$root, config$output$cellchat, config$output$tables)
  output_data_dir <- file.path(config$base_dir, config$output$root, config$output$cellchat)
  
  # 如果没有提供seurat对象，尝试加载
  if (is.null(seurat_obj)) {
    log_message("Loading annotated Seurat object...")
    seurat_obj <- safe_read_rds(file.path(config$base_dir, config$output$root, "seurat_obj.annotated.rds"))
  }
  
  # 确保有celltype注释
  if (!"celltype" %in% colnames(seurat_obj@meta.data)) {
    stop("seurat_obj must have 'celltype' column in meta.data")
  }
  
  # ========== 1. 按样本拆分并运行CellChat ==========
  sample_names <- config$data$sample_names
  cellchat_list <- list()
  
  for (sample_name in sample_names) {
    log_message(paste("Processing sample:", sample_name))
    
    # 提取样本
    seurat_sample <- subset(seurat_obj, subset = orig.ident == sample_name)
    
    # 运行CellChat
    cellchat_list[[sample_name]] <- run_cellchat_single_sample(
      seurat_sample,
      sample_name,
      config,
      output_data_dir
    )
  }
  
  # ========== 2. 比较样本 ==========
  if (length(cellchat_list) > 1) {
    cellchat_merged <- compare_cellchat_samples(
      cellchat_list,
      sample_names,
      config,
      output_fig_dir,
      output_tab_dir
    )
  } else {
    log_message("Only one sample, skipping comparison")
    cellchat_merged <- NULL
  }
  
  # ========== 3. 单样本可视化 ==========
  log_message("Creating individual sample visualizations...")
  
  for (sample_name in sample_names) {
    cellchat <- cellchat_list[[sample_name]]
    
    # Circle plot
    pdf(file = file.path(output_fig_dir, paste0(sample_name, "_circle_plot.pdf")), 
        width = 10, height = 10)
    
    netVisual_circle(cellchat@net$count, 
                    vertex.weight = as.numeric(table(cellchat@idents)),
                    weight.scale = TRUE, 
                    label.edge = FALSE,
                    title.name = paste(sample_name, "- Number of interactions"))
    
    netVisual_circle(cellchat@net$weight, 
                    vertex.weight = as.numeric(table(cellchat@idents)),
                    weight.scale = TRUE, 
                    label.edge = FALSE,
                    title.name = paste(sample_name, "- Interaction weights/strength"))
    
    dev.off()
    
    # Heatmap
    pdf(file = file.path(output_fig_dir, paste0(sample_name, "_heatmap.pdf")), 
        width = 8, height = 8)
    
    netVisual_heatmap(cellchat, 
                     color.heatmap = "Reds",
                     title.name = paste(sample_name, "- Interaction Heatmap"))
    
    dev.off()
  }
  
  log_message("========== CellChat Analysis Completed ==========")
  
  return(list(
    cellchat_list = cellchat_list,
    cellchat_merged = cellchat_merged
  ))
}

# 如果直接运行此脚本
if (sys.nframe() == 0) {
  cellchat_results <- run_cellchat_analysis()
}


