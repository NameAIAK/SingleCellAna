# 分析前检查清单 ✅

在运行分析之前，请确保完成以下检查：

## 📋 必需步骤

### ✅ 1. R和RStudio已安装
- [ ] R版本 ≥ 4.0.0
- [ ] RStudio已安装（推荐但非必需）

检查R版本：
```r
R.version.string
```

---

### ✅ 2. 必需R包已安装

**基础包**（必需）：
- [ ] Seurat
- [ ] tidyverse
- [ ] ggplot2
- [ ] dplyr
- [ ] tidyr
- [ ] patchwork
- [ ] openxlsx
- [ ] homologene

快速安装：
```r
# 安装基础包
install.packages(c("Seurat", "tidyverse", "patchwork", "openxlsx"))

# 安装Bioconductor包
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("homologene")
```

**批次校正**（强烈推荐）：
- [ ] harmony

```r
install.packages("harmony")
```

**高级分析**（可选，根据需要安装）：
- [ ] monocle（轨迹分析）
- [ ] monocle3（轨迹分析）
- [ ] slingshot（轨迹分析）
- [ ] CellChat（细胞通讯）

```r
# 轨迹分析包
BiocManager::install(c("monocle", "monocle3"))
BiocManager::install("slingshot")

# CellChat（参考官方安装指南）
# devtools::install_github("sqjin/CellChat")
```

检查包是否安装：
```r
required_packages <- c("Seurat", "tidyverse", "harmony", "openxlsx")
installed <- sapply(required_packages, requireNamespace, quietly = TRUE)
print(installed)
```

---

### ✅ 3. 数据准备

- [ ] 10X数据已下载并解压
- [ ] 数据位于正确的路径
- [ ] 数据包含以下文件：
  - `barcodes.tsv.gz`（或 `barcodes.tsv`）
  - `features.tsv.gz`（或 `genes.tsv`）
  - `matrix.mtx.gz`（或 `matrix.mtx`）

数据结构示例：
```
/data/EdenSC/2025822kidney/
├── GJ24395_4_4/
│   └── filtered_feature_bc_matrix/
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
└── GJ24395_5_4/
    └── filtered_feature_bc_matrix/
        ├── barcodes.tsv.gz
        ├── features.tsv.gz
        └── matrix.mtx.gz
```

---

### ✅ 4. 配置文件已修改

打开 `config.R` 并修改：

- [ ] `base_dir` - 工作目录路径
- [ ] `data$dir` - 数据路径（每个样本）
- [ ] `data$sample_names` - 样本名称
- [ ] `data$species` - 物种（"mouse" 或 "human"）

最小配置示例：
```r
CONFIG <- list(
  base_dir = '/your/working/directory/',  # ← 修改这里
  
  data = list(
    dir = c(
      "/path/to/sample1/filtered_feature_bc_matrix",  # ← 修改这里
      "/path/to/sample2/filtered_feature_bc_matrix"   # ← 修改这里
    ),
    sample_names = c('Sample1', 'Sample2'),  # ← 修改这里
    species = "mouse"  # ← 修改这里: "mouse" 或 "human"
  )
  # ... 其他参数使用默认值即可
)
```

---

### ✅ 5. 磁盘空间充足

预估所需空间：
- 输入数据：取决于数据大小
- 中间文件：约为输入数据的 3-5倍
- 图片和表格：约 100-500 MB

检查可用空间：
```bash
# Linux/Mac
df -h .

# Windows PowerShell
Get-PSDrive
```

建议：**至少保留10GB可用空间**

---

## 📝 可选步骤（推荐）

### ✅ 6. 参数调整（根据数据特点）

根据预实验或经验调整QC参数：

```r
# 在 config.R 中
qc = list(
  min_genes = 200,      # 最少基因数（建议：200-500）
  max_genes = 4000,     # 最多基因数（建议：3000-6000）
  max_mt = 5,           # 最大线粒体%（建议：5-20）
  min_cells = 3         # 基因在最少细胞数中表达
)
```

参考建议：
- **高质量数据**：min_genes=200, max_genes=4000, max_mt=5
- **一般数据**：min_genes=300, max_genes=5000, max_mt=10
- **挑战性数据**：min_genes=500, max_genes=6000, max_mt=15

---

### ✅ 7. Marker基因列表准备

如果有特定的marker基因，修改 `config.R` 中的 `markers` 列表：

```r
markers = list(
  general = c(
    'Gene1', 'Gene2', 'Gene3',  # 添加你的marker基因
    # ...
  ),
  pt_seg = c(
    'PTGene1', 'PTGene2',  # PT分段相关基因
    # ...
  )
)
```

---

### ✅ 8. 计算资源设置

根据电脑配置调整并行核心数：

```r
# 在 config.R 中
parallel = list(
  use_parallel = TRUE,
  n_cores = 10  # 根据你的CPU核心数调整（建议使用总核心数的50-80%）
)
```

检查CPU核心数：
```r
parallel::detectCores()
```

---

## 🚀 准备就绪！

如果所有必需步骤都已完成，你就可以开始分析了！

### 推荐的第一次运行方式：

```r
# 1. 设置工作目录
setwd("/your/working/directory/")

# 2. 运行快速分析测试
source("main.R")
results <- run_quick_analysis()

# 3. 检查结果
# 查看 results/01_QC/figures/ 下的QC图
# 查看 results/02_Clustering/figures/ 下的聚类图
# 查看 results/03_Annotation/figures/ 下的细胞类型图

# 4. 如果结果满意，运行完整分析
results <- run_complete_analysis()
```

---

## 🔍 问题排查

### 如果遇到错误：

**1. 包加载错误**
```
Error in library(xxx) : there is no package called 'xxx'
```
→ 安装缺失的包：`install.packages("xxx")`

**2. 路径错误**
```
Error: Directory does not exist
```
→ 检查 config.R 中的路径是否正确，使用绝对路径

**3. 内存错误**
```
Error: cannot allocate vector of size...
```
→ 减少并行核心数，或分模块运行

**4. 数据读取错误**
```
Error in Read10X: ...
```
→ 检查数据格式和文件完整性

---

## 📞 获取帮助

如果检查清单都完成了但仍有问题：

1. **查看文档**：
   - 完整文档：`README.md`
   - 快速开始：`QUICK_START.md`
   - 项目总览：`PROJECT_OVERVIEW.md`

2. **查看示例**：
   ```r
   source("run_example.R")
   show_menu()
   ```

3. **查看帮助**：
   ```r
   source("main.R")
   print_usage()
   ```

4. **联系分析人员**

---

## ✨ 提示

- 第一次运行建议使用 `run_quick_analysis()`
- 确认结果无误后再运行 `run_complete_analysis()`
- 定期查看 `results/` 文件夹下的输出
- 保存好配置文件，方便以后重复分析

**祝分析顺利！** 🎊


