# Marker基因参考索引

本文档提供小鼠和人类单细胞转录组marker基因的快速索引。

---

## 文档结构

### 📁 按物种分类

#### 🐭 [小鼠Markers](MARKERS_MOUSE.md)
- 包含所有小鼠组织的细胞类型marker基因
- 使用小写基因名（如 `Cd3e`, `Nphs1`）
- 适用于小鼠scRNA-seq数据分析
- 每个参考文献包含完整标题和PubMed ID

#### 🧑 [人类Markers](MARKERS_HUMAN.md)
- 包含所有人类组织的细胞类型marker基因
- 使用大写基因名（如 `CD3E`, `NPHS1`）
- 适用于人类scRNA-seq数据分析
- 每个参考文献包含完整标题和PubMed ID

---

## 涵盖的组织类型

两个文档都包含以下8个主要组织：

1. **肾脏组织** - 肾小管、足细胞、系膜细胞等
2. **免疫系统** - T/B/NK细胞、巨噬细胞、DC等
3. **神经系统** - 神经元、胶质细胞等
4. **肝脏组织** - 肝细胞、内皮细胞、星状细胞等
5. **肺部组织** - 肺泡上皮、支气管上皮等
6. **心脏组织** - 心肌细胞、内皮细胞等
7. **肠道组织** - 肠上皮细胞、间质细胞等
8. **皮肤组织** - 角质形成细胞、黑色素细胞等

---

## 使用指南

### 1. 选择正确的文档
- 分析小鼠数据 → 使用 `MARKERS_MOUSE.md`
- 分析人类数据 → 使用 `MARKERS_HUMAN.md`

### 2. 查找特定组织
- 打开对应文档
- 使用目录快速跳转到目标组织
- 查找所需细胞类型的marker基因

### 3. 跨物种分析
如果需要对比小鼠和人类数据：
- 打开两个文档
- 对比相同细胞类型的marker基因
- 注意基因名的差异（大小写）

### 4. 引用参考文献
- 每个组织部分都包含完整的参考文献列表
- 每个文献包含：
  - 作者姓名
  - 发表年份
  - 文章标题
  - 期刊名称
  - 卷号和页码
  - **PubMed ID** (可直接链接访问)
- 使用marker基因时请引用相应的原始文献

---

## 快速参考

### 免疫系统常用Markers

| 细胞类型 | 小鼠 | 人类 |
|---------|------|------|
| T细胞 | Cd3e, Cd3d | CD3E, CD3D |
| CD4+ T细胞 | Cd4 | CD4 |
| CD8+ T细胞 | Cd8a | CD8A |
| B细胞 | Cd19, Cd79a | CD19, CD79A |
| NK细胞 | Nkg7 | NKG7 |
| 巨噬细胞 | Cd68, Cd163 | CD68, CD163 |

### 肾脏常用Markers

| 细胞类型 | 小鼠 | 人类 |
|---------|------|------|
| 近端小管 | Slc17a3, Lrp2 | SLC17A3, LRP2 |
| 足细胞 | Nphs1, Nphs2 | NPHS1, NPHS2 |
| 亨利袢 | Slc12a1, Umod | SLC12A1, UMOD |

---

## 配置文件中使用Markers

在 `config.R` 中，根据物种设置marker基因：

```r
# 对于小鼠数据
markers = c(
  'Slc17a3', 'Lrp2',  # PT
  'Nphs1', 'Nphs2',   # Podocytes
  'Cd3e', 'Cd3d'      # T cells
)

# 对于人类数据
markers = c(
  'SLC17A3', 'LRP2',  # PT
  'NPHS1', 'NPHS2',   # Podocytes
  'CD3E', 'CD3D'      # T cells
)
```

---

## 相关资源

### 在线数据库
- **PanglaoDB**: https://panglaodb.se/markers.html
- **CellMarker**: http://xteam.xbio.top/CellMarker/
- **Human Cell Atlas**: https://www.humancellatlas.org/
- **Mouse Cell Atlas**: https://db.cngb.org/MCA/

### 文献搜索
- 各marker文档中包含详细的参考文献
- 每个文献都有PubMed ID，可直接访问
- 建议引用原始研究的文献

### PubMed搜索
使用PubMed ID可以快速访问原始文献：
- 格式: https://pubmed.ncbi.nlm.nih.gov/[PMID]
- 例如: https://pubmed.ncbi.nlm.nih.gov/28622514

---

## 更新与维护

- 文档定期更新以包含最新的marker基因
- 所有参考文献都经过仔细验证
- 如发现错误，请联系维护者
- 欢迎贡献新的组织类型和细胞类型marker

---

**最后更新**: 2024

**维护者**: Single Cell Analysis Team

**注意**: 本文档专门用于**单细胞转录组**分析，不包含空间转录组相关内容。
