# ========================================
# 通用函数库
# ========================================

# 加载必要的包
load_packages <- function() {
  packages <- c(
    "Seurat", "tidyverse", "patchwork", "ggplot2", "dplyr", "tidyr",
    "openxlsx", "homologene", "harmony"
  )
  
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      stop(paste("Package", pkg, "is not installed. Please install it first."))
    }
  }
  
  cat("All required packages loaded successfully.\n")
}

# 智能保存图片函数 - 根据内容自动调整大小
smart_save_plot <- function(plot_obj, 
                            filename, 
                            output_dir,
                            base_width = 6, 
                            base_height = 6,
                            format = "pdf",
                            scale_factor = 1) {
  
  # 确保输出目录存在
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  filepath <- file.path(output_dir, paste0(filename, ".", format))
  
  # 根据图类型自动调整大小
  width <- base_width * scale_factor
  height <- base_height * scale_factor
  
  # 尝试从plot对象获取信息来调整大小
  if (inherits(plot_obj, "patchwork")) {
    # 对于patchwork对象，根据面板数量调整
    n_plots <- length(plot_obj)
    if (n_plots > 1) {
      width <- base_width * ceiling(sqrt(n_plots))
      height <- base_height * ceiling(sqrt(n_plots))
    }
  } else if (inherits(plot_obj, "ggplot")) {
    # 检查是否有facet
    if (!is.null(plot_obj$facet) && inherits(plot_obj$facet, "FacetWrap")) {
      # 有facet的情况
      width <- base_width * 1.5
      height <- base_height * 1.5
    }
  }
  
  # 保存图片
  if (format == "pdf") {
    pdf(file = filepath, width = width, height = height)
    print(plot_obj)
    dev.off()
  } else if (format == "png") {
    png(filename = filepath, width = width, height = height, units = "in", res = 300)
    print(plot_obj)
    dev.off()
  }
  
  cat("Plot saved to:", filepath, "\n")
  return(filepath)
}

# 保存表格函数
save_table <- function(data, 
                      filename, 
                      output_dir,
                      format = "xlsx") {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  filepath <- file.path(output_dir, paste0(filename, ".", format))
  
  if (format == "xlsx") {
    write.xlsx(data, filepath, rowNames = TRUE)
  } else if (format == "csv") {
    write.csv(data, filepath, row.names = TRUE)
  }
  
  cat("Table saved to:", filepath, "\n")
  return(filepath)
}

# 批量保存多个图片
save_plot_list <- function(plot_list, 
                           prefix,
                           output_dir,
                           base_width = 6,
                           base_height = 6,
                           format = "pdf") {
  
  if (!is.list(plot_list)) {
    stop("plot_list must be a list of plot objects")
  }
  
  for (i in seq_along(plot_list)) {
    plot_name <- names(plot_list)[i]
    if (is.null(plot_name) || plot_name == "") {
      plot_name <- i
    }
    filename <- paste0(prefix, "_", plot_name)
    smart_save_plot(
      plot_list[[i]], 
      filename, 
      output_dir,
      base_width = base_width,
      base_height = base_height,
      format = format
    )
  }
}

# 计算并保存QC统计
calculate_qc_stats <- function(seurat_before, seurat_after) {
  pre_counts <- table(seurat_before$orig.ident)
  post_counts <- table(seurat_after$orig.ident)
  
  stats <- data.frame(
    Sample = names(pre_counts),
    Pre_Filtered = as.numeric(pre_counts),
    Post_Filtered = as.numeric(post_counts[match(names(pre_counts), names(post_counts))])
  )
  
  stats$Percentage_Remaining <- round(stats$Post_Filtered / stats$Pre_Filtered * 100, 2)
  stats$Cells_Removed <- stats$Pre_Filtered - stats$Post_Filtered
  stats$Percentage_Removed <- 100 - stats$Percentage_Remaining
  
  return(stats)
}

# 自动生成DotPlot，根据基因数量调整高度
auto_dotplot <- function(seurat_obj,
                        features,
                        group_by = "seurat_clusters",
                        base_height = 6,
                        base_width = 8) {
  
  n_features <- length(unique(features))
  
  # 根据基因数量自动调整高度
  height <- base_height
  if (n_features > 20) {
    height <- base_height + (n_features - 20) * 0.2
  }
  
  p <- DotPlot(seurat_obj, group.by = group_by, features = unique(features)) + 
    coord_flip()
  
  return(list(plot = p, width = base_width, height = height))
}

# 自动生成FeaturePlot，根据基因数量调整布局
auto_featureplot <- function(seurat_obj,
                            features,
                            ncol = NULL) {
  
  n_features <- length(features)
  
  # 自动确定列数
  if (is.null(ncol)) {
    if (n_features <= 4) {
      ncol <- 2
    } else if (n_features <= 9) {
      ncol <- 3
    } else {
      ncol <- 4
    }
  }
  
  nrow <- ceiling(n_features / ncol)
  
  width <- ncol * 4
  height <- nrow * 4
  
  p <- FeaturePlot(object = seurat_obj, features = features, ncol = ncol)
  
  return(list(plot = p, width = width, height = height))
}

# 生成细胞比例图
plot_cell_proportion <- function(seurat_obj,
                                group_by = "celltype",
                                split_by = "orig.ident",
                                colors = NULL) {
  
  ratio <- seurat_obj@meta.data %>%
    group_by(!!sym(split_by), !!sym(group_by)) %>%
    dplyr::count() %>%
    group_by(!!sym(split_by)) %>%
    mutate(Percentage = n / sum(n) * 100)
  
  p_percentage <- ggplot(ratio, aes(x = !!sym(split_by), y = Percentage, fill = !!sym(group_by))) +
    geom_col() +
    ylab('Percentage (%)') +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (!is.null(colors)) {
    p_percentage <- p_percentage + scale_fill_manual(values = colors)
  }
  
  ratio_count <- seurat_obj@meta.data %>%
    group_by(!!sym(split_by), !!sym(group_by)) %>%
    dplyr::count() %>%
    group_by(!!sym(split_by)) %>%
    mutate(count = n)
  
  p_count <- ggplot(ratio_count, aes(x = !!sym(split_by), y = count, fill = !!sym(group_by))) +
    geom_col() +
    ylab('Cell Count') +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (!is.null(colors)) {
    p_count <- p_count + scale_fill_manual(values = colors)
  }
  
  return(list(
    plot_percentage = p_percentage,
    plot_count = p_count,
    data_percentage = ratio,
    data_count = ratio_count
  ))
}

# 自动设置并行计算
setup_parallel <- function(n_cores = NULL, max_size = 100000) {
  if (is.null(n_cores)) {
    n_cores <- parallel::detectCores() - 1
  }
  
  # 设置future全局变量最大大小（单位：MB）
  # 默认100GB，足够处理大型Seurat对象
  options(future.globals.maxSize = max_size * 1024^2)
  
  future::plan("multisession", workers = n_cores)
  cat("Parallel computing setup with", n_cores, "cores.\n")
  cat("Future globals max size set to", max_size, "MB\n")
}

# 日志记录函数
log_message <- function(message, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s: %s\n", timestamp, level, message))
}

# 检查并创建RDS文件
save_rds_with_backup <- function(object, filename, backup = TRUE) {
  if (file.exists(filename) && backup) {
    backup_name <- paste0(filename, ".backup.", format(Sys.time(), "%Y%m%d_%H%M%S"))
    file.copy(filename, backup_name)
    cat("Backup created:", backup_name, "\n")
  }
  
#   saveRDS(object, filename)
  cat("Object saved to:", filename, "\n")
}

# 安全读取RDS
safe_read_rds <- function(filename) {
  if (!file.exists(filename)) {
    stop(paste("File not found:", filename))
  }
  
  obj <- tryCatch({
    readRDS(filename)
  }, error = function(e) {
    stop(paste("Error reading RDS file:", e$message))
  })
  
  cat("Successfully loaded:", filename, "\n")
  return(obj)
}

