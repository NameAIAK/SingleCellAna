# ========================================
# 单细胞数据分析配置文件
# ========================================

# 工作目录配置
CONFIG <- list(
  # 基础路径
  base_dir = './',
  
  # 数据输入
  data = list(
    dir = c(
      "../GJ24395_4_4/filtered_feature_bc_matrix",
      "../GJ24395_5_4/filtered_feature_bc_matrix"
    ),
    sample_names = c('MA7', 'SA7'),
    group1 = NULL,   # 如有分组可填写为c('组1', '组2'), 否则为NULL
    group2 = NULL,   # 如有分组可填写为c('分组A', '分组B'), 否则为NULL
    species = "mouse"  # "human" or "mouse"
  ),
  
  # 输出目录结构
  output = list(
    root = "results_kidney1027",
    qc = "01_QC",
    clustering = "02_Clustering",
    annotation = "03_Annotation",
    trajectory = "04_Trajectory",
    cellchat = "05_CellChat",
    milor = "06_MiloR",
    scenic = "07_SCENIC",
    scvelo = "08_scVelo",
    fastcnv = "09_FastCNV",
    figures = "figures",
    tables = "tables"
  ),
  
  # QC参数
  qc = list(
    min_genes = 200,
    max_genes = 4000,
    max_mt = 5,
    min_cells = 3
  ),
  
  # 降维聚类参数
  clustering = list(
    n_features = 2000,
    n_pcs = 15,
    resolution = 0.8,
    vars_to_regress = c("nFeature_RNA", "nCount_RNA", "percent.mt", "S.Score", "G2M.Score"),
    # 可选的降维聚类参数组合（用于测试不同参数）
    test_params = data.frame(
      Dim = c(10, 10, 10, 15, 15, 15, 20, 20, 20, 30, 30, 30),
      resolution = c(0.3, 0.5, 0.8, 0.3, 0.5, 0.8, 0.3, 0.5, 0.8, 0.3, 0.5, 0.8)
    )
  ),
  
  # Harmony参数
  harmony = list(
    use_harmony = TRUE,
    group_by = "orig.ident"
  ),
  
  # 图片参数
  plot = list(
    default_width = 6,
    default_height = 6,
    dpi = 300,
    format = "pdf"  # "pdf" or "png"
  ),
  
  # 细胞类型marker基因
  markers = c(
    'Slc17a3', 'Lrp2', 'Slc5a2',  # PT (proximal tubule)
    'Slc12a1', 'Umod',  # LOH (loop of Henle)
    'Slc12a3', 'Pvalb',  # DCT (distal convoluted tubule)
    'Aqp2', 'Hsd11b2',  # PC (principal cells)
    'Atp6v1g3', 'Atp6v0d2',  # IC (intercalated cells)
    'Nphs1', 'Nphs2',  # Podo (podocytes)
    'Pecam1', 'Kdr', 'Flt1', 'Nrp1',  # Endo (endothelial)
    'Pdgfrb', 'Acta2', 'Dcn', 'Col3a1',  # Stroma/Fibroblast
    'C1qa', 'C1qb', 'Cd68',  # Macro (macrophages)
    'S100a8', 'S100a9',  # Neutro (neutrophils)
    'Cd79a', 'Cd79b', 'Cd19',  # B cells
    'Cd3e', 'Cd3d', 'Cd4', 'Cd8a',  # T cells
    'Ccr7', 'Cxcr3', 'Nkg7', 'Gzma',  # NK cells
    'Top2a', 'Mki67', 'Cenpf'  # Proliferating
  ),
  
  # 细胞类型颜色
  colors = c(
    'PT' = '#BC9DCC',
    'LOH' = '#377EB8',
    'DCT' = '#4DAF4A',
    'PC' = '#984EA3',
    'IC' = '#F29403',
    'Podo' = '#F781BF',
    'Endo' = '#E41A1C',
    'Stroma' = '#A65628',
    'Macro' = '#54B0E4',
    'Neutro' = '#222F75',
    'B' = '#FFFF99',
    'T' = '#FB8072',
    'NK' = '#80B1D3',
    'Prolif' = '#FDB462'
  ),
    # 轨迹分析参数
  trajectory = list(
    celltype_column = "celltype",
    lowerDetectionLimit=0.5,
    min_expression = 0.1,
    min_cellper = 0.01,
    min_mean_expression = 0.3,
    qval_threshold = 1e-5
  ),

  # CellChat参数
  cellchat = list(
    min_cells = 10,
    database = "Secreted Signaling",  # 可选: "Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"
    species = "mouse"  # "human" or "mouse"
  ),

  # MiloR参数（差异丰度分析）
  milor = list(
    k = 30,  # KNN图中的k值
    d = 30,  # 降维维度
    min_nhood = 50,  # 最小邻域大小
    alpha = 0.1  # FDR阈值
  ),

  # SCENIC参数（转录因子活性推断）
  scenic = list(
    species = "mgi",  # "hgnc" for human, "mgi" for mouse
    db_motif_version = "v9",  # cisTarget databases version
    n_top_genes = 6000,  # 用于SCENIC分析的高变基因数
    min_spearman_corr = 0.1,  # 最小相关性阈值
    auc_threshold = 0.05  # AUC阈值用于定义AUCell得分
  ),

  # scVelo参数（RNA velocity分析）
  scvelo = list(
    mode = "dynamical",  # "stochastic", "deterministic", "dynamical"
    fit_kappa = TRUE,  # 是否拟合kappa
    n_top_genes = 2000,  # 用于velocity分析的高变基因数
    min_gene_counts = 20  # 基因的最小计数
  ),

  # FastCNV参数（拷贝数变异分析）
  fastcnv = list(
    cutoff = 0.1,  # 基因表达阈值
    cluster_by_groups = TRUE,  # 是否按组聚类
    denoise = TRUE,  # 是否去噪
    use_hmm = TRUE,  # 是否使用HMM
    reference_celltypes = NULL,  # 参考细胞类型（NULL表示自动选择）
    cnv_threshold = 0.5  # CNV评分阈值，用于识别恶性细胞
  ),

  # 并行计算
  parallel = list(
    use_parallel = TRUE,
    n_cores = 1
  )
)

# 创建输出目录结构
create_output_dirs <- function(config = CONFIG) {
  base_output <- file.path(config$base_dir, config$output$root)
  
  dirs <- c(
    base_output,
    file.path(base_output, config$output$qc, config$output$figures),
    file.path(base_output, config$output$qc, config$output$tables),
    file.path(base_output, config$output$clustering, config$output$figures),
    file.path(base_output, config$output$clustering, config$output$tables),
    file.path(base_output, config$output$annotation, config$output$figures),
    file.path(base_output, config$output$annotation, config$output$tables),
    file.path(base_output, config$output$trajectory, config$output$figures),
    file.path(base_output, config$output$trajectory, config$output$tables),
    file.path(base_output, config$output$cellchat, config$output$figures),
    file.path(base_output, config$output$cellchat, config$output$tables),
    file.path(base_output, config$output$milor, config$output$figures),
    file.path(base_output, config$output$milor, config$output$tables),
    file.path(base_output, config$output$scenic, config$output$figures),
    file.path(base_output, config$output$scenic, config$output$tables),
    file.path(base_output, config$output$scvelo, config$output$figures),
    file.path(base_output, config$output$scvelo, config$output$tables),
    file.path(base_output, config$output$fastcnv, config$output$figures),
    file.path(base_output, config$output$fastcnv, config$output$tables)
  )
  
  for (dir in dirs) {
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE)
      cat("Created directory:", dir, "\n")
    }
  }
  
  invisible(NULL)
}

