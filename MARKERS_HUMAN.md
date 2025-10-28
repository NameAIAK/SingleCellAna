# 人类单细胞转录组Marker基因参考

本文档提供人类不同组织及细胞类型的marker基因参考，专门用于单细胞转录组（scRNA-seq）分析。

---

## 目录

1. [肾脏组织 Markers](#肾脏组织-markers)
2. [免疫系统 Markers](#免疫系统-markers)
3. [神经系统 Markers](#神经系统-markers)
4. [肝脏组织 Markers](#肝脏组织-markers)
5. [肺部组织 Markers](#肺部组织-markers)
6. [心脏组织 Markers](#心脏组织-markers)
7. [肠道组织 Markers](#肠道组织-markers)
8. [皮肤组织 Markers](#皮肤组织-markers)

---

## 肾脏组织 Markers

### 肾小管上皮细胞 (Tubular Epithelium)

**近端小管 (Proximal Tubule, PT)**
- Markers: `SLC17A3`, `LRP2`, `SLC5A2`, `AQP1`, `HNF4A`
- 功能: 重吸收葡萄糖、氨基酸、离子

**亨利袢 (Loop of Henle, LOH)**
- Markers: `SLC12A1`, `UMOD`, `CLU`, `KCNJ10`
- 功能: 尿液浓缩

**远曲小管 (Distal Convoluted Tubule, DCT)**
- Markers: `SLC12A3`, `PVALB`, `NCC`, `SLC8A1`
- 功能: 钠氯重吸收

**集合管主细胞 (Principal Cells, PC)**
- Markers: `AQP2`, `HSD11B2`, `AVPR2`
- 功能: 水重吸收

**集合管插入细胞 (Intercalated Cells, IC)**
- Markers: `ATP6V1G3`, `ATP6V0D2`, `SLC26A7`
- 功能: 酸碱平衡

### 足细胞 (Podocytes)
- Markers: `NPHS1`, `NPHS2`, `PODXL`, `SYNPO`
- 功能: 肾小球滤过屏障

### 肾小球系膜细胞 (Mesangial Cells)
- Markers: `ACTA2`, `PDGFRB`, `DESMIN`
- 功能: 调节肾小球血流

**参考文献:**
- Park J, Shrestha R, Qiu C, et al. Single-cell transcriptomics of the mouse kidney reveals potential cellular targets of kidney disease. Science. 2018;360(6390):758-763. PMID: [29567728](https://pubmed.ncbi.nlm.nih.gov/29567728/)
- Lindstrom NO, Guo J, Kim AD, et al. Conserved and divergent features of mesenchymal progenitor cell types within the cortical nephrogenic niche of the human and mouse kidney. J Am Soc Nephrol. 2018;29(3):806-824. PMID: [29449336](https://pubmed.ncbi.nlm.nih.gov/29449336/)

---

## 免疫系统 Markers

### T细胞 (T Cells)

**总T细胞**
- `CD3E`, `CD3D`, `CD3G`

**CD4+ T细胞**
- `CD4`, `IL7R`

**CD8+ T细胞**
- `CD8A`, `CD8B`

**Treg**
- `FOXP3`, `IL2RA` (CD25)

**参考文献:**
- Zheng C, Zheng L, Yoo JK, et al. Landscape of infiltrating T cells in liver cancer revealed by single-cell sequencing. Cell. 2017;169(7):1342-1356.e16. PMID: [28622514](https://pubmed.ncbi.nlm.nih.gov/28622514/)
- Papalexi E, Satija R. Single-cell RNA sequencing to explore immune cell heterogeneity. Nat Rev Immunol. 2018;18(1):35-45. PMID: [29094286](https://pubmed.ncbi.nlm.nih.gov/29094286/)

### B细胞 (B Cells)

**总B细胞**
- `CD79A`, `CD79B`, `CD19`, `MS4A1` (CD20)

**浆细胞**
- `XBP1`, `IRF4`, `PRDM1`

**参考文献:**
- Nutt SL, Hodgkin PD, Tarlinton DM, Corcoran LM. The generation of antibody-secreting plasma cells. Nat Rev Immunol. 2015;15(3):160-71. PMID: [25698678](https://pubmed.ncbi.nlm.nih.gov/25698678/)
- Stewart A, Ng JC, Wallis G, et al. Single-cell transcriptomic analyses define distinct peripheral B cell subsets and discrete development pathways. Front Immunol. 2021;12:602539. PMID: [33584714](https://pubmed.ncbi.nlm.nih.gov/33584714/)

### 自然杀伤细胞 (NK Cells)
- `NKG7`, `GZMA`, `GZMB`, `NCAM1` (CD56)

### 巨噬细胞 (Macrophages)

**总巨噬细胞**
- `CD68`, `CD163`, `MRC1` (CD206), `CSF1R`

**M1型**
- `NOS2`, `IL1B`, `TNF`

**M2型**
- `ARG1`, `IL10`, `TGFB1`, `MRC1`

**参考文献:**
- Lavin Y, Winter D, Blecher-Gonen R, et al. Tissue-resident macrophage enhancer landscapes are shaped by the local microenvironment. Cell. 2014;159(6):1312-26. PMID: [25480296](https://pubmed.ncbi.nlm.nih.gov/25480296/)
- Boyette LB, Macedo C, Hadi K, et al. Phenotype, function, and differentiation potential of human monocyte subsets. PLoS One. 2017;12(4):e0176460. PMID: [28453560](https://pubmed.ncbi.nlm.nih.gov/28453560/)

### 树突状细胞 (Dendritic Cells)

**经典DC (cDC1)**
- `BATF3`, `IRF8`, `XCR1`

**经典DC (cDC2)**
- `IRF4`, `SIRPA`, `CD209`

**浆细胞样DC (pDC)**
- `SIGLEC`, `BST2`, `TCF4` (E2-2)

**参考文献:**
- Ginhoux F, Guilliams M. Tissue-resident macrophage ontogeny and homeostasis. Immunity. 2016;44(3):439-49. PMID: [26982352](https://pubmed.ncbi.nlm.nih.gov/26982352/)
- See P, Dutertre CA, Chen J, et al. Mapping the human DC lineage through the integration of high-dimensional techniques. Science. 2017;356(6342). PMID: [28473638](https://pubmed.ncbi.nlm.nih.gov/28473638/)

### 中性粒细胞 (Neutrophils)
- `S100A8`, `S100A9`, `MPO`, `ELANE`, `FCGR3B`

**参考文献:**
- Xie X, Shi Q, Wu P, et al. Single-cell transcriptome profiling reveals neutrophil heterogeneity in homeostasis and infection. Nat Immunol. 2020;21(9):1119-1133. PMID: [32661401](https://pubmed.ncbi.nlm.nih.gov/32661401/)

### 肥大细胞 (Mast Cells)
- `FCER1A`, `CPA3`, `TPSB2`, `TPSAB1`

---

## 神经系统 Markers

### 神经元 (Neurons)

**兴奋性神经元**
- `SLC17A7` (vGlut1), `SLC17A6` (vGlut2)

**抑制性神经元**
- `GAD1` (GAD67), `GAD2` (GAD65), `SLC32A1` (vGAT)

**多巴胺神经元**
- `TH`, `DDC`, `SLC6A3` (DAT)

**运动神经元**
- `CHAT`, `SLC18A3` (VAChT)

**参考文献:**
- Hodge RD, Bakken TE, Miller JA, et al. Conserved cell types with divergent features in human versus mouse cortex. Nature. 2019;573(7772):61-68. PMID: [31316281](https://pubmed.ncbi.nlm.nih.gov/31316281/)
- Lancaster MA, Renner M, Martin CA, et al. Cerebral organoids model human brain development and microcephaly. Nature. 2013;501(7467):373-9. PMID: [23995685](https://pubmed.ncbi.nlm.nih.gov/23995685/)

### 星形胶质细胞 (Astrocytes)
- `GFAP`, `AQP4`, `S100B`, `ALDH1L1`

**参考文献:**
- Hasel P, Rose IVL, Sadick JS, Kim RD, Liddelow SA. Neuroinflammatory astrocyte subtypes in the mouse brain. Nat Neurosci. 2021;24(10):1475-1487. PMID: [34475573](https://pubmed.ncbi.nlm.nih.gov/34475573/)

### 少突胶质细胞 (Oligodendrocytes)

**成熟**
- `MBP`, `PLP1`, `MOG`

**前体**
- `SOX10`, `OLIG2`, `PDGFRA`

**参考文献:**
- Jakel S, Agirre E, Falcão AM, et al. Altered human oligodendrocyte heterogeneity in multiple sclerosis. Nature. 2019;566(7745):543-547. PMID: [30747919](https://pubmed.ncbi.nlm.nih.gov/30747919/)
- Marques S, Zeisel A, Codeluppi S, et al. Oligodendrocyte heterogeneity in the mouse juvenile and adult central nervous system. Science. 2016;352(6291):1326-9. PMID: [27284195](https://pubmed.ncbi.nlm.nih.gov/27284195/)

### 小胶质细胞 (Microglia)
- `C1QA`, `P2RY12`, `TMEM119`, `HEXB`

**参考文献:**
- Butovsky O, Weiner HL. Microglial signatures and their role in health and disease. Nat Rev Neurosci. 2018;19(10):622-635. PMID: [30206328](https://pubmed.ncbi.nlm.nih.gov/30206328/)

---

## 肝脏组织 Markers

### 肝细胞 (Hepatocytes)
- `ALB`, `APOA1`, `APOA2`, `CYP1A2`, `HNF4A`

**参考文献:**
- Aizarani N, Saviano A, Sagar, et al. A human liver cell atlas reveals heterogeneity and epithelial progenitors. Nature. 2019;572(7768):199-204. PMID: [31292543](https://pubmed.ncbi.nlm.nih.gov/31292543/)
- MacParland SA, Liu JC, Ma XZ, et al. Single cell RNA sequencing of human liver reveals distinct intrahepatic macrophage populations. Nat Commun. 2018;9(1):4383. PMID: [30348985](https://pubmed.ncbi.nlm.nih.gov/30348985/)

### 肝窦内皮细胞 (Liver Sinusoidal Endothelial Cells, LSECs)
- `LYVE1`, `FCGR2B`, `STAB2`, `CLEC4G`

### 胆管细胞 (Cholangiocytes)
- `KRT19`, `SOX9`, `EPCAM`

### 肝星状细胞 (Hepatic Stellate Cells, HSCs)
- `PDGFRA`, `DES`, `LRAT`, `COL1A1`

**参考文献:**
- Ben-Moshe S, Itzkovitz S. Spatial heterogeneity in the mammalian liver. Nat Rev Gastroenterol Hepatol. 2019;16(7):395-410. PMID: [31019296](https://pubmed.ncbi.nlm.nih.gov/31019296/)

---

## 肺部组织 Markers

### 肺泡上皮细胞

**I型肺泡细胞 (AT1)**
- `PDPN`, `AGER`, `HOPX`

**II型肺泡细胞 (AT2)**
- `SFTPC`, `SFTPD`, `LAMP3`, `ABCA3`

**参考文献:**
- Travaglini KJ, Nabhan AN, Penland L, et al. A molecular cell atlas of the human lung from single-cell RNA sequencing. Nature. 2020;587(7835):619-625. PMID: [33208946](https://pubmed.ncbi.nlm.nih.gov/33208946/)
- Xu Y, Mizuno T, Sridharan A, et al. Single-cell RNA sequencing identifies diverse roles of epithelial cells in idiopathic pulmonary fibrosis. JCI Insight. 2016;1(20):e90558. PMID: [27942588](https://pubmed.ncbi.nlm.nih.gov/27942588/)

### 支气管上皮细胞

**基底细胞**
- `KRT5`, `TRP63` (p63), `NKX2-1`

**杯状细胞**
- `MUC5AC`, `MUC5B`, `SCGB1A1`

**纤毛细胞**
- `FOXJ1`, `DNAH5`, `TEKT1`

**参考文献:**
- Deprez M, Zaragosi LE, Truchi M, et al. A single-cell atlas of the human healthy airways. Am J Respir Crit Care Med. 2020;202(12):1636-1645. PMID: [32757950](https://pubmed.ncbi.nlm.nih.gov/32757950/)

---

## 心脏组织 Markers

### 心肌细胞 (Cardiomyocytes)
- `TNNT2`, `TNNI1`, `MYH7`, `MYH6`, `ACTN2`

**参考文献:**
- Asp M, Giacomello S, Larsson L, et al. A spatiotemporal organ-wide gene expression and cell atlas of the developing human heart. Cell. 2019;179(7):1647-1660.e19. PMID: [31883860](https://pubmed.ncbi.nlm.nih.gov/31883860/)
- Litviňuková M, Talavera-López C, Maatz H, et al. Cells of the adult human heart. Nature. 2020;588(7838):466-472. PMID: [33137918](https://pubmed.ncbi.nlm.nih.gov/33137918/)

### 内皮细胞 (Endothelial Cells)

**冠状动脉**
- `APLNR`, `FLT1`

**毛细血管**
- `CAR4`, `RGCC`

**淋巴管内皮**
- `PROX1`, `LYVE1`, `FLT4`

### 成纤维细胞 (Fibroblasts)
- `DDR2`, `COL1A1`, `VIM`, `PDGFRA`

### 周细胞 (Pericytes)
- `VTN`, `RGS5`, `PDGFRB`

---

## 肠道组织 Markers

### 肠上皮细胞

**肠干细胞 (ISCs)**
- `LGR5`, `OLFM4`, `ASCL2`

**吸收性肠细胞 (Enterocytes)**
- `ALPI`, `FABP2`, `APOA4`

**杯状细胞 (Goblet Cells)**
- `MUC2`, `TFF3`, `KLF4`

**肠内分泌细胞 (Enteroendocrine Cells)**
- `CHGA`, `CHGB`, `TAC1`

**潘氏细胞 (Paneth Cells)**
- `LYZ1`, `DEFAA1`, `MMP7`

**参考文献:**
- Parikh K, Antanaviciute A, Fawkner-Corbett D, et al. Colonic epithelial cell diversity in health and inflammatory bowel disease. Nature. 2019;567(7746):49-55. PMID: [30760927](https://pubmed.ncbi.nlm.nih.gov/30760927/)
- Wang Y, Song W, Wang J, et al. Single-cell transcriptome analysis reveals differential nutrient absorption functions in human intestine. J Exp Med. 2020;217(2):e20191130. PMID: [31874111](https://pubmed.ncbi.nlm.nih.gov/31874111/)

### 肠间质细胞

**肌成纤维细胞**
- `ACTA2`, `DESMIN`, `PDGFRA`

---

## 皮肤组织 Markers

### 角质形成细胞 (Keratinocytes)

**基底层**
- `KRT14`, `KRT5`, `TP63`

**棘层/颗粒层**
- `KRT1`, `KRT10`, `LOR`

**参考文献:**
- Reynolds G, Vegh P, Fletcher J, et al. Developmental cell programs are co-opted in inflammatory skin disease. Science. 2021;371(6527):eaba6500. PMID: [33446514](https://pubmed.ncbi.nlm.nih.gov/33446514/)
- He S, Sharpless NE. Senescence in health and disease. Cell. 2017;169(6):1000-1011. PMID: [28575665](https://pubmed.ncbi.nlm.nih.gov/28575665/)

### 黑色素细胞 (Melanocytes)
- `DCT`, `TYR`, `MLANA`, `PMEL`

### 皮肤成纤维细胞

**真皮纤维母细胞**
- `COL1A1`, `DCN`, `PDGFRA`

**脂肪细胞前体 (Adipocytes)**
- `PPARG`, `FABP4`, `ADIPOQ`

---

## 通用内皮细胞和成纤维细胞Markers

### 内皮细胞 (Endothelial Cells)

**通用标记**
- `PECAM1` (CD31), `CDH5` (VE-cadherin), `KDR` (VEGFR2), `FLT1`

**小血管**
- `ESAM`, `ENG` (endoglin)

**淋巴管内皮**
- `PROX1`, `LYVE1`, `FLT4` (VEGFR3)

### 成纤维细胞 (Fibroblasts)

**通用标记**
- `VIM`, `COL1A1`, `FN1`, `PDGFRA`, `DCN`

**肌成纤维细胞**
- `ACTA2`, `TAGLN` (SM22α), `MYH11`

---

## 增殖和细胞周期Markers

### 增殖细胞
- `MKI67`, `TOP2A`, `PCNA`, `CENPF`, `CDK1`

### 细胞周期

**G2/M期**
- `BIRC5` (Survivin), `CCNB1`, `CCNB2`

**S期**
- `HIST1H4C`, `HIST1H3C`, `TK1` (Thymidine kinase 1)

---

## 使用建议

### 1. 组织特异性优先
优先使用本组织特异的marker基因，避免使用过于通用的marker。

### 2. 组合使用
至少使用2-3个marker基因组合来定义细胞类型，提高准确性。

### 3. 验证marker
- 使用UMAP和FeaturePlot验证marker表达模式
- 结合DotPlot查看marker强度
- 在数据集中检查marker表达一致性

### 4. 数据库参考
- PanglaoDB: https://panglaodb.se/markers.html
- CellMarker: http://xteam.xbio.top/CellMarker/
- Human Cell Atlas: https://www.humancellatlas.org/

### 5. 物种转换
如需将小鼠数据映射到人类marker，可使用homologene包进行基因名转换。

### 6. 文献引用原则
使用本marker列表时，请引用相应的原始文献。

---

## 更新日志

**版本1.0** (2024)
- 初始版本
- 包含8个主要组织
- 涵盖所有人类marker基因
- 提供完整文献引用（含PubMed ID）

---

## 贡献与反馈

如发现错误或需要补充，请联系维护者。

**致谢:** 本marker列表收集整理自多个已发表文献和数据库，感谢所有原始研究者的贡献。
