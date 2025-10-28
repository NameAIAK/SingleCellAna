# 快速开始指南

## 5分钟上手

### 第1步：配置参数（2分钟）

编辑 `config.R` 文件，只需修改以下几个关键参数：

```r
# 1. 设置工作目录
base_dir = '/data/EdenSC/2025822kidney/ana1013/',  # 改成你的路径

# 2. 设置数据路径
data = list(
  dir = c(
    "path/to/sample1/filtered_feature_bc_matrix",  # 改成你的数据路径
    "path/to/sample2/filtered_feature_bc_matrix"
  ),
  sample_names = c('MA7', 'SA7'),  # 改成你的样本名
  species = "mouse"  # 或 "human"
),

# 3. 调整QC参数（可选）
qc = list(
  min_genes = 200,
  max_genes = 4000,
  max_mt = 5
)
```

### 第2步：运行分析（1行代码）

打开R或RStudio，运行：

```r
source("main.R")
results <- run_quick_analysis()  # 快速模式（推荐初次使用）
```

或运行完整分析：

```r
results <- run_complete_analysis()  # 包含所有模块
```

### 第3步：查看结果（2分钟）

所有结果保存在 `results/` 文件夹下：

```
results/
├── 01_QC/figures/              ← QC图片在这里
├── 02_Clustering/figures/      ← 聚类图在这里  
├── 03_Annotation/figures/      ← 细胞类型图在这里
└── ANALYSIS_SUMMARY.txt        ← 分析摘要
```

打开PDF文件查看结果！

---

## 推荐运行方式

### 方式1：快速分析（适合初次尝试）

```r
source("main.R")
results <- run_quick_analysis()
```

这会运行：
- ✅ 数据加载和QC
- ✅ 降维聚类  
- ✅ 细胞类型注释

跳过耗时的：
- ⏭️ PT亚群分析
- ⏭️ 轨迹分析
- ⏭️ CellChat

**预计时间**：10-30分钟（取决于数据大小）

### 方式2：跳过耗时模块（推荐）

```r
source("main.R")
results <- run_full_analysis(
  skip_trajectory = TRUE,   # 轨迹分析比较慢
  skip_cellchat = TRUE      # CellChat比较慢
)
```

这会运行：
- ✅ 数据加载和QC
- ✅ 降维聚类
- ✅ 细胞类型注释
- ✅ PT亚群分析

**预计时间**：30-60分钟

### 方式3：完整分析

```r
source("main.R")
results <- run_complete_analysis()
```

运行所有模块。

**预计时间**：1-3小时（取决于数据大小和电脑性能）

---

## 常见场景

### 场景1：只想看细胞类型

```r
source("main.R")

# 运行到注释即可
results <- run_full_analysis(
  skip_pt_analysis = TRUE,
  skip_trajectory = TRUE,
  skip_cellchat = TRUE
)

# 查看细胞类型
table(results$seurat_obj$celltype)
```

### 场景2：只关注PT细胞

```r
source("main.R")

# 运行到PT分析
results <- run_full_analysis(
  skip_trajectory = TRUE,
  skip_cellchat = TRUE
)

# PT细胞在这里
scPT <- results$scPT
table(scPT$PTseg)  # 查看PT分段
```

### 场景3：分析中断了，想继续

```r
source("main.R")

# 假设已完成QC和聚类，从注释开始
results <- run_full_analysis(
  skip_qc = TRUE,           # 跳过已完成的
  skip_clustering = TRUE,   # 跳过已完成的
  skip_annotation = FALSE   # 从这里开始
)
```

### 场景4：只想运行某个模块

```r
source("main.R")

# 只运行QC
qc_results <- run_module("qc")

# 只运行聚类
clustering_results <- run_module("clustering")

# 只运行注释
annotation_results <- run_module("annotation")
```

---

## 查看结果

### 1. 查看分析摘要

```r
# 打开文本文件
file.show("results/ANALYSIS_SUMMARY.txt")
```

### 2. 查看关键图片

**QC结果**：
- `results/01_QC/figures/02_qc_violin_before.pdf` - 过滤前QC
- `results/01_QC/figures/05_qc_violin_after.pdf` - 过滤后QC
- `results/01_QC/figures/06_filtering_comparison.pdf` - 过滤对比

**聚类结果**：
- `results/02_Clustering/figures/04_umap_clusters_after_harmony.pdf` - UMAP聚类图

**细胞类型**：
- `results/03_Annotation/figures/03_umap_celltype.pdf` - 细胞类型UMAP
- `results/03_Annotation/figures/05_marker_dotplot_celltype.pdf` - Marker基因

**PT分析**：
- `results/04_PT_Analysis/figures/06_pt_umap_segments.pdf` - PT分段

### 3. 读取对象进行自定义分析

```r
library(Seurat)

# 读取注释后的对象
seurat_obj <- readRDS("results/Kidney_seurat_obj.annotated.rds")

# 自定义可视化
DimPlot(seurat_obj, group.by = "celltype")
FeaturePlot(seurat_obj, features = c("Slc17a3", "Pecam1"))

# 查看统计
table(seurat_obj$celltype)
table(seurat_obj$celltype, seurat_obj$orig.ident)
```

---

## 调整参数

### 细胞过滤太严格？

修改 `config.R`：

```r
qc = list(
  min_genes = 200,
  max_genes = 6000,    # 增加上限
  max_mt = 10          # 放宽线粒体阈值
)
```

### 聚类太粗？

修改 `config.R`：

```r
clustering = list(
  resolution = 1.2     # 增大分辨率获得更多cluster
)
```

### 聚类太细？

修改 `config.R`：

```r
clustering = list(
  resolution = 0.5     # 减小分辨率获得更少cluster
)
```

---

## 故障排除

### 问题1：找不到数据文件

**错误**：`Error: Directory does not exist`

**解决**：检查 `config.R` 中的路径是否正确

```r
# 使用绝对路径
dir = c(
  "/full/path/to/sample1/filtered_feature_bc_matrix",
  "/full/path/to/sample2/filtered_feature_bc_matrix"
)
```

### 问题2：内存不足

**错误**：`Error: cannot allocate vector of size...`

**解决方法**：
1. 使用更严格的QC参数过滤更多细胞
2. 减少并行核心数
3. 分模块运行

```r
# 在config.R中
parallel = list(
  use_parallel = TRUE,
  n_cores = 10  # 减少核心数
)
```

### 问题3：Harmony/Monocle/CellChat包没安装

**解决**：安装相应的包

```r
# Harmony
install.packages("harmony")

# Monocle
BiocManager::install("monocle")
BiocManager::install("monocle3")

# CellChat
# 参考官方安装指南
```

或跳过这些模块：

```r
results <- run_full_analysis(
  skip_trajectory = TRUE,
  skip_cellchat = TRUE
)
```

---

## 获取帮助

### 查看使用说明

```r
source("main.R")
print_usage()
```

### 查看示例

```r
source("run_example.R")
show_menu()
```

### 查看完整文档

阅读 `README.md` 文件了解详细信息。

---

**祝分析顺利！如有问题请查看README.md或联系分析人员。** 📊✨


