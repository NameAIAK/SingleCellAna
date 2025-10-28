# 单细胞RNA测序数据自动化分析流程

## 概述

这是一个优化的、模块化的单细胞RNA测序数据分析流程，专门用于单细胞样本的分析。该流程具有以下特点：

- ✅ **模块化设计**：每个分析步骤独立成模块，可单独运行或组合运行
- ✅ **自动化**：根据数据自动调整图片尺寸和布局
- ✅ **结构化输出**：所有结果按模块分类保存到不同文件夹
- ✅ **灵活配置**：通过配置文件轻松调整参数
- ✅ **错误处理**：完善的日志记录和错误处理机制

## 文件结构

```
project/
├── config.R                      # 配置文件（修改这里的参数）
├── utils.R                       # 通用工具函数
├── main.R                        # 主运行脚本
├── module_01_data_loading_qc.R   # 模块1：数据加载和质量控制
├── module_02_clustering.R        # 模块2：降维聚类和批次校正
├── module_03_annotation.R        # 模块3：细胞类型注释
├── module_04_trajectory.R        # 模块4：轨迹分析
├── module_05_cellchat.R          # 模块5：细胞通讯分析
├── module_06_milor.R             # 模块6：差异丰度分析 (MiloR)
├── module_07_scenic.R            # 模块7：转录因子活性推断 (SCENIC)
├── module_08_scvelo.R            # 模块8：RNA velocity分析 (scVelo)
├── module_09_fastcnv.R           # 模块9：拷贝数变异分析 (FastCNV/inferCNV)
├── run_example.R                 # 示例运行脚本
├── MARKERS_INDEX.md              # Marker基因索引
├── MARKERS_MOUSE.md              # 小鼠Marker基因参考
├── MARKERS_HUMAN.md              # 人类Marker基因参考
└── README.md                     # 本文档
```

## 输出结构

所有分析结果保存在 `results/` 目录下：

```
results/
├── 01_QC/
│   ├── figures/          # QC相关图片
│   └── tables/           # QC统计表格
├── 02_Clustering/
│   ├── figures/          # 聚类和降维图片
│   └── tables/           # Marker基因表格
├── 03_Annotation/
│   ├── figures/          # 细胞类型注释图片
│   └── tables/           # 细胞比例统计
├── 04_Trajectory/
│   ├── figures/          # 轨迹分析图片
│   └── tables/           # 轨迹相关基因
├── 05_CellChat/
│   ├── figures/          # 细胞通讯图片
│   └── tables/           # 通讯网络表格
├── 06_MiloR/
│   ├── figures/          # 差异丰度图片
│   └── tables/           # DA结果表格
├── 07_SCENIC/
│   ├── figures/          # 转录因子活性图片
│   └── tables/           # Regulon活动表格
├── 08_scVelo/
│   ├── figures/          # RNA velocity图片
│   └── tables/           # Velocity相关表格
├── 09_FastCNV/
│   ├── figures/          # CNV分析图片
│   └── tables/           # CNV评分和恶性细胞统计
└── ANALYSIS_SUMMARY.txt  # 分析摘要报告
```

## 快速开始

### 1. 安装依赖包

```r
# 基础包
install.packages(c("Seurat", "tidyverse", "patchwork", "ggplot2", 
                   "dplyr", "tidyr", "openxlsx"))

# Bioconductor包
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("homologene"))

# Harmony批次校正
install.packages("harmony")

# 轨迹分析包（可选）
BiocManager::install(c("monocle", "monocle3", "slingshot"))

# 细胞通讯分析包（可选）
# 参考 CellChat 官方安装指南

# MiloR差异丰度分析（可选）
BiocManager::install(c("miloR", "SingleCellExperiment"))

# SCENIC转录因子分析（可选）
# devtools::install_github('aertslab/SCENIC')
# install.packages("AUCell", "RcisTarget")

# scVelo RNA velocity（可选，需要Python环境）
# pip install scvelo anndata numpy pandas scanpy

# FastCNV拷贝数变异分析（可选）
BiocManager::install("infercnv")
```

### 2. 修改配置文件

编辑 `config.R` 文件，修改以下关键参数：

```r
CONFIG <- list(
  # 修改工作目录
  base_dir = '/your/data/path/',
  
  # 修改数据路径
  data = list(
    dir = c(
      "path/to/sample1/filtered_feature_bc_matrix",
      "path/to/sample2/filtered_feature_bc_matrix"
    ),
    sample_names = c('Sample1', 'Sample2'),
    ...
  ),
  
  # 其他参数根据需要调整...
)
```

### 3. 运行分析

#### 方法1：运行完整流程

```r
# 在R中运行
source("main.R")

# 运行完整分析（包括所有模块）
results <- run_complete_analysis()

# 或运行快速分析（仅QC+聚类+注释）
results <- run_quick_analysis()
```

#### 方法2：运行特定模块

```r
source("main.R")

# 单独运行某个模块
qc_obj <- run_module("qc")
clustered_obj <- run_module("clustering")
annotated_obj <- run_module("annotation")
trajectory_results <- run_module("trajectory")
cellchat_results <- run_module("cellchat")
milor_results <- run_module("milor")
scenic_results <- run_module("scenic")
scvelo_results <- run_module("scvelo")
fastcnv_results <- run_module("fastcnv")
```

#### 方法3：自定义运行

```r
source("main.R")

# 跳过某些模块
results <- run_full_analysis(
  skip_qc = FALSE,           # 运行QC
  skip_clustering = FALSE,   # 运行聚类
  skip_annotation = FALSE,   # 运行注释
  skip_trajectory = TRUE,    # 跳过轨迹分析（耗时）
  skip_cellchat = TRUE,      # 跳过CellChat（耗时）
  skip_milor = TRUE,         # 跳过MiloR（需要分组）
  skip_scenic = TRUE,        # 跳过SCENIC（耗时）
  skip_scvelo = TRUE,        # 跳过scVelo（需要Python）
  skip_fastcnv = TRUE        # 跳过FastCNV（需要参考细胞）
)
```

## 模块说明

### 模块1：数据加载和质量控制

- 读取10X数据
- 计算QC指标（基因数、UMI数、线粒体百分比等）
- QC可视化
- 细胞过滤
- 细胞周期评分

**输出**：
- QC指标小提琴图
- 相关性散点图
- 过滤统计表格
- 过滤后的Seurat对象

### 模块2：降维聚类和批次校正

- 数据标准化
- 寻找高变基因
- PCA降维
- Harmony批次校正（可选）
- UMAP可视化
- 聚类分析
- 寻找marker基因

**输出**：
- Elbow图
- UMAP聚类图
- 批次校正前后对比图
- Marker基因表格和热图

### 模块3：细胞类型注释

- 基于marker基因注释细胞类型
- 生成DotPlot和FeaturePlot
- 细胞类型比例分析


**输出**：
- 细胞类型UMAP图
- Marker基因DotPlot
- 细胞比例柱状图
- 注释统计表格

### 模块4：轨迹分析

支持三种轨迹分析方法：

1. **Monocle2**：经典的DDRTree轨迹分析
2. **Monocle3**：最新的轨迹推断方法
3. **Slingshot**：基于最小生成树的轨迹分析

**输出**：
- 轨迹图
- 拟时序图
- 轨迹相关基因
- BEAM分析热图（Monocle2）

### 模块5：细胞通讯分析（CellChat）

- 推断细胞-细胞通讯网络
- 比较不同样本的通讯模式
- 信号通路分析
- 配体-受体对分析

**输出**：
- 通讯网络Circle图
- 通讯差异图
- Bubble plot
- 信号通路可视化
- 通讯网络表格

### 模块6：差异丰度分析（MiloR）

- KNN图构建
- 邻域定义和计数
- 差异丰度检验
- 空间校正的FDR

**输出**：
- 差异丰度Nhood图
- Nhood大小和P值分布
- 显著DA结果表格
- Milo对象

**注意**：需要先在config.R中定义group1和group2分组。

### 模块7：转录因子活性推断（SCENIC）

- 共表达网络构建
- RcisTarget motif分析
- AUCell活性评分

**输出**：
- 转录因子活性热图
- Regulon活动分数
- 说明文档

**注意**：完整SCENIC分析需要下载cisTarget数据库。当前为简化集成版本，建议使用pySCENIC。

### 模块8：RNA Velocity分析（scVelo）

- RNA剪切动力学推断
- Velocity嵌入可视化
- 伪时间估计

**输出**：
- Velocity流线图
- Velocity嵌入图
- 伪时间图

**注意**：需要Python环境和spliced/unspliced count数据。当前生成Python脚本和说明文档，需要手动运行scVelo。

### 模块9：拷贝数变异分析（FastCNV/inferCNV）

- 使用inferCNV推断拷贝数变异
- 计算每个细胞的CNV评分
- 识别潜在的恶性细胞
- 分析恶性细胞在不同细胞类型中的分布

**输出**：
- CNV评分分布图
- CNV评分UMAP图
- 按细胞类型分组的CNV评分
- 恶性细胞预测图
- 恶性细胞统计表格
- CNV评分详细表格
- inferCNV输出文件

**注意**：需要参考细胞类型作为对照。可在config.R中指定，或由系统自动选择免疫细胞类型作为参考。

## 参数配置说明

在 `config.R` 中可调整的主要参数：

### QC参数

```r
qc = list(
  min_genes = 200,     # 每个细胞最少基因数
  max_genes = 4000,    # 每个细胞最多基因数（过滤doublets）
  max_mt = 5,          # 最大线粒体百分比
  min_cells = 3        # 基因在最少细胞数中表达
)
```

### 聚类参数

```r
clustering = list(
  n_features = 2000,   # 高变基因数量
  n_pcs = 15,          # PCA主成分数量
  resolution = 0.8,    # 聚类分辨率
  vars_to_regress = c("nFeature_RNA", "nCount_RNA", 
                      "percent.mt", "S.Score", "G2M.Score")
)
```

### 图片参数

```r
plot = list(
  default_width = 6,
  default_height = 6,
  dpi = 300,
  format = "pdf"       # "pdf" 或 "png"
)
```

### MiloR参数

```r
milor = list(
  k = 30,              # KNN图中的k值
  d = 30,              # 降维维度
  min_nhood = 50,      # 最小邻域大小
  alpha = 0.1          # FDR阈值
)
```

### SCENIC参数

```r
scenic = list(
  species = "mgi",                    # "mgi" for mouse, "hgnc" for human
  db_motif_version = "v9",            # cisTarget databases version
  n_top_genes = 6000,                 # 高变基因数
  min_spearman_corr = 0.1,            # 最小相关性阈值
  auc_threshold = 0.05                # AUC阈值
)
```

### scVelo参数

```r
scvelo = list(
  mode = "dynamical",         # "stochastic", "deterministic", "dynamical"
  fit_kappa = TRUE,           # 是否拟合kappa
  n_top_genes = 2000,         # 高变基因数
  min_gene_counts = 20        # 基因最小计数
)
```

### FastCNV参数

```r
fastcnv = list(
  cutoff = 0.1,                    # 基因表达阈值
  cluster_by_groups = TRUE,        # 是否按组聚类
  denoise = TRUE,                  # 是否去噪
  use_hmm = TRUE,                  # 是否使用HMM
  reference_celltypes = NULL,      # 参考细胞类型（NULL表示自动选择）
  cnv_threshold = 0.5              # CNV评分阈值，用于识别恶性细胞
)
```

## 高级功能

### 1. 自动图片尺寸调整

工具函数会根据内容自动调整图片大小：

```r
# 根据基因数量自动调整DotPlot高度
dotplot_result <- auto_dotplot(seurat_obj, genes, group_by = 'celltype')

# 根据基因数量自动调整FeaturePlot布局
featureplot_result <- auto_featureplot(seurat_obj, genes)
```

### 2. 智能图片保存

```r
# 自动创建目录并保存图片
smart_save_plot(
  plot_obj, 
  filename = "my_plot",
  output_dir = "output/figures",
  base_width = 6,
  base_height = 6,
  format = "pdf"
)
```

### 3. 并行计算

```r
# 在配置文件中启用并行计算
parallel = list(
  use_parallel = TRUE,
  n_cores = 50
)
```

### 4. 数据备份

所有保存的RDS文件会自动创建备份：

```r
save_rds_with_backup(object, "filename.rds", backup = TRUE)
```

## 常见问题

### Q1: 如何修改细胞类型注释？

编辑 `module_03_annotation.R` 中的 `annotation_map`：

```r
annotation_map <- list(
  'CellType1' = c(0, 1, 2),  # 将cluster 0,1,2 注释为CellType1
  'CellType2' = c(3, 4),
  ...
)
```

### Q2: 如何只运行某些样本？

修改 `config.R` 中的样本信息：

```r
data = list(
  dir = c("path/to/sample1"),  # 只保留需要的样本
  sample_names = c('Sample1'),
  ...
)
```

### Q3: 内存不足怎么办？

1. 减少并行核心数
2. 分模块运行
3. 使用更严格的QC过滤

### Q4: 如何更换marker基因？

修改 `config.R` 中的 `markers` 列表：

```r
markers = list(
  general = c('Gene1', 'Gene2', ...)
)
```

## 引用

如果使用此流程发表文章，请引用以下软件：

- Seurat: Hao et al., Cell 2021
- Harmony: Korsunsky et al., Nat Methods 2019
- Monocle: Trapnell et al., Nat Biotechnol 2014; Cao et al., Nature 2019
- Slingshot: Street et al., BMC Genomics 2018
- CellChat: Jin et al., Nat Commun 2021
- MiloR: Dann et al., Nat Biotechnol 2022

**Marker基因参考**: 详见marker基因文档：
- `MARKERS_INDEX.md` - 快速索引和使用指南
- `MARKERS_MOUSE.md` - 小鼠marker基因及文献引用
- `MARKERS_HUMAN.md` - 人类marker基因及文献引用

## 联系方式

如有问题或建议，请联系分析人员。

## 更新日志

---

**祝分析顺利！** 🎉



