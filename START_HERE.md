# 🎯 从这里开始！

## 欢迎使用单细胞RNA测序自动化分析流程！

这个优化的分析系统将帮助你：
- ✨ 自动完成从QC到细胞通讯的全流程分析
- 📊 自动调整图片大小，生成高质量图表
- 📁 自动组织结果到结构化文件夹
- ⚡ 灵活运行，可选择任意模块组合

---

## 🚀 三步开始分析

### 第1步：检查准备工作（5分钟）

打开 **CHECKLIST.md**，确保：
- [ ] R包已安装（Seurat, tidyverse, harmony等）
- [ ] 数据已准备好（10X格式）
- [ ] 磁盘空间充足（≥10GB）

```r
# 快速检查R包
packages <- c("Seurat", "tidyverse", "harmony", "openxlsx")
installed <- sapply(packages, requireNamespace, quietly = TRUE)
print(installed)  # 应该全部为 TRUE
```

### 第2步：修改配置文件（2分钟）

打开 **config.R**，修改4个关键参数：

```r
CONFIG <- list(
  # 1. 工作目录
  base_dir = '/data/EdenSC/2025822kidney/ana1013/',  # ← 改成你的路径
  
  data = list(
    # 2. 数据路径
    dir = c(
      "../GJ24395_4_4/filtered_feature_bc_matrix",  # ← 改成你的数据
      "../GJ24395_5_4/filtered_feature_bc_matrix"
    ),
    # 3. 样本名称
    sample_names = c('MA7', 'SA7'),  # ← 改成你的样本名
    
    # 4. 物种
    species = "mouse"  # ← mouse 或 human
  )
  # ... 其他参数保持默认即可
)
```

### 第3步：运行分析（1行代码）

打开R或RStudio：

```r
# 设置工作目录
setwd("/your/working/directory/")

# 运行快速分析（推荐首次使用）
source("main.R")
results <- run_quick_analysis()

# 查看结果
# 打开 results/ 文件夹查看所有图表和数据
```

**就这么简单！** 🎉

---

## 📚 文档导航

| 文档 | 用途 | 阅读时间 |
|------|------|---------|
| **START_HERE.md** | 👈 当前文件，快速入门 | 3分钟 |
| **CHECKLIST.md** | 分析前检查清单 | 5分钟 |
| **QUICK_START.md** | 详细的快速开始指南 | 10分钟 |
| **README.md** | 完整功能文档 | 20分钟 |
| **PROJECT_OVERVIEW.md** | 项目技术总览 | 15分钟 |
| **FILES_CREATED.md** | 文件清单和说明 | 5分钟 |

**建议阅读顺序**：
1. START_HERE.md（当前文件）→ 了解最基本的使用
2. CHECKLIST.md → 确认准备工作
3. QUICK_START.md → 详细的使用方法
4. README.md → 深入了解所有功能

---

## 🎮 运行方式选择

### 方式1：快速模式（推荐新手）⚡

适合：第一次使用，想快速看到结果

```r
source("main.R")
results <- run_quick_analysis()
```

包含：QC + 聚类 
时间：10-30分钟  
输出：基本的聚类分析结果

### 方式2：标准模式（推荐）✨

适合：大多数分析场景

```r
source("main.R")
results <- run_full_analysis(
  skip_trajectory = TRUE,   # 轨迹分析较慢，可选
  skip_cellchat = TRUE      # CellChat较慢，可选
)
```

包含：QC + 聚类 + 注释 
时间：30-60分钟  
输出：完整的细胞类型

### 方式3：完整模式 🚀

适合：需要全部分析

```r
source("main.R")
results <- run_complete_analysis()
```

包含：所有模块  
时间：1-3小时  
输出：包括轨迹和细胞通讯的完整分析

### 方式4：自定义模式 🎨

适合：只需要特定分析

```r
source("main.R")

# 只运行QC和聚类
obj <- run_module("qc")
obj <- run_module("clustering")

# 或者跳过特定模块
results <- run_full_analysis(
  skip_qc = FALSE,           # 运行
  skip_clustering = FALSE,   # 运行
  skip_annotation = FALSE,   # 运行
  skip_pt_analysis = TRUE,   # 跳过
  skip_trajectory = TRUE,    # 跳过
  skip_cellchat = TRUE       # 跳过
)
```

---

## 📊 结果在哪里？

所有结果自动保存在 **results/** 文件夹：

```
results/
├── 01_QC/figures/              ← QC图表
├── 02_Clustering/figures/      ← 聚类UMAP图
├── 03_Annotation/figures/      ← 细胞类型图
├── 04_PT_Analysis/figures/     ← PT亚群分析
├── 05_Trajectory/figures/      ← 轨迹图（如果运行）
├── 06_CellChat/figures/        ← 细胞通讯图（如果运行）
└── ANALYSIS_SUMMARY.txt        ← 分析摘要报告
```

**必看图片**：
1. `01_QC/figures/06_filtering_comparison.pdf` - 细胞过滤效果
2. `02_Clustering/figures/04_umap_clusters_after_harmony.pdf` - 聚类结果
3. `03_Annotation/figures/03_umap_celltype.pdf` - 细胞类型
4. `03_Annotation/figures/06_celltype_proportion_percentage.pdf` - 细胞比例

---

## 💡 常见使用场景

### 场景1：第一次分析新数据

```r
# 1. 修改 config.R 中的数据路径
# 2. 快速测试
source("main.R")
results <- run_quick_analysis()

# 3. 检查QC和聚类结果
# 4. 如果满意，运行完整分析
results <- run_complete_analysis()
```

### 场景2：调整参数重新分析

```r
# 1. 修改 config.R 中的参数（如QC阈值、聚类分辨率）
# 2. 重新运行
source("main.R")
results <- run_full_analysis(
  skip_qc = FALSE,      # 重新QC
  skip_clustering = FALSE  # 重新聚类
)
```

### 场景3：只需要基本分析

```r
source("main.R")
results <- run_quick_analysis()  # 只运行QC、聚类
```

### 场景4：分析中断了

```r
# 假设已完成QC和聚类，从注释继续
source("main.R")
results <- run_full_analysis(
  skip_qc = TRUE,           # 跳过已完成的
  skip_clustering = TRUE,   # 跳过已完成的
  skip_annotation = FALSE   # 从这里开始
)
```

---

## 🔧 常见问题快速解决

### Q1: 包没装怎么办？

```r
# 安装基础包
install.packages(c("Seurat", "tidyverse", "patchwork", "openxlsx"))

# 安装Bioconductor包
BiocManager::install("homologene")

# 安装Harmony
install.packages("harmony")
```

### Q2: 路径找不到？

使用**绝对路径**：
```r
dir = c(
  "/full/path/to/sample1/filtered_feature_bc_matrix",
  "/full/path/to/sample2/filtered_feature_bc_matrix"
)
```

### Q3: 内存不足？

```r
# 在 config.R 中减少并行核心数
parallel = list(
  n_cores = 10  # 减小这个数字
)

# 或者分模块运行
run_module("qc")
run_module("clustering")
```

### Q4: 细胞过滤太严格？

```r
# 在 config.R 中放宽参数
qc = list(
  max_mt = 10,     # 从5增加到10
  max_genes = 6000  # 从4000增加到6000
)
```

---

## 🎓 学习资源

**立即可用**：
- 查看 `run_example.R` 中的8个示例
- 运行 `source("run_example.R"); show_menu()` 查看示例菜单

**深入学习**：
- Seurat官方教程：https://satijalab.org/seurat/
- 单细胞最佳实践：https://www.sc-best-practices.org/

---

## ✅ 准备好了吗？

如果你已经：
- ✅ 安装了R包
- ✅ 准备好了数据
- ✅ 修改了config.R

那就开始吧！

```r
# 在R中运行
setwd("/your/working/directory/")
source("main.R")
results <- run_quick_analysis()
```

**10-30分钟后，你就能看到完整的分析结果！** 🎉

---

## 📞 需要更多帮助？

- 📖 详细使用方法 → 阅读 **QUICK_START.md**
- 🔍 功能说明 → 阅读 **README.md**
- ⚙️ 技术细节 → 阅读 **PROJECT_OVERVIEW.md**
- ✅ 准备工作 → 阅读 **CHECKLIST.md**
- 💻 示例代码 → 查看 **run_example.R**

---

**祝你分析顺利！有任何问题欢迎查看文档或联系分析人员。** 🚀✨

*让单细胞分析变得简单高效！*



