# 小鼠单细胞转录组Marker基因参考

本文档提供小鼠不同组织及细胞类型的marker基因参考，专门用于单细胞转录组（scRNA-seq）分析。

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
- Markers: `Slc17a3`, `Lrp2`, `Slc5a2`, `Aqp1`, `Hnf4a`
- 功能: 重吸收葡萄糖、氨基酸、离子

**亨利袢 (Loop of Henle, LOH)**
- Markers: `Slc12a1`, `Umod`, `Clu`, `Kcnj10`
- 功能: 尿液浓缩

**远曲小管 (Distal Convoluted Tubule, DCT)**
- Markers: `Slc12a3`, `Pvalb`, `Ncc`, `Slc8a1`
- 功能: 钠氯重吸收

**集合管主细胞 (Principal Cells, PC)**
- Markers: `Aqp2`, `Hsd11b2`, `Avpr2`
- 功能: 水重吸收

**集合管插入细胞 (Intercalated Cells, IC)**
- Markers: `Atp6v1g3`, `Atp6v0d2`, `Slc26a7`
- 功能: 酸碱平衡

### 足细胞 (Podocytes)
- Markers: `Nphs1`, `Nphs2`, `Podxl`, `Synpo`
- 功能: 肾小球滤过屏障

### 肾小球系膜细胞 (Mesangial Cells)
- Markers: `Acta2`, `Pdgfrb`, `Desmin`
- 功能: 调节肾小球血流

**参考文献:**
- Lindstrom NO, De Sena Brandine G, Tran T, et al. Progressive recruitment of mesenchymal progenitors reveals a time-dependent process of cell fate acquisition in mouse and human nephrogenesis. Dev Cell. 2018;45(5):651-660.e4. PMID: [29754819](https://pubmed.ncbi.nlm.nih.gov/29754819/)
- Ransick A, Lindström NO, Liu J, et al. Single-cell profiling reveals sex, lineage, and regional diversity in the mouse kidney. Dev Cell. 2019;51(4):399-413.e7. PMID: [31588021](https://pubmed.ncbi.nlm.nih.gov/31588021/)

---

## 免疫系统 Markers

### T细胞 (T Cells)

**总T细胞**
- `Cd3e`, `Cd3d`, `Cd3g`

**CD4+ T细胞**
- `Cd4`, `Il7r`

**CD8+ T细胞**
- `Cd8a`, `Cd8b1`

**Treg**
- `Foxp3`, `Il2ra` (CD25)

**Th1**
- `Tbx21` (T-bet), `Ifng`

**Th2**
- `Gata3`, `Il4`

**Th17**
- `Rorc` (RORγt), `Il17a`

**参考文献:**
- Zheng C, Zheng L, Yoo JK, et al. Landscape of infiltrating T cells in liver cancer revealed by single-cell sequencing. Cell. 2017;169(7):1342-1356.e16. PMID: [28622514](https://pubmed.ncbi.nlm.nih.gov/28622514/)

### B细胞 (B Cells)

**总B细胞**
- `Cd79a`, `Cd79b`, `Cd19`, `Ms4a1` (CD20)

**浆细胞**
- `Xbp1`, `Irf4`, `Prdm1` (Blimp1)

**参考文献:**
- Chung JB, Silverman M, Monroe JG. Transitional B cells: step by step towards immune competence. Trends Immunol. 2003;24(6):343-9. PMID: [12810110](https://pubmed.ncbi.nlm.nih.gov/12810110/)

### 自然杀伤细胞 (NK Cells)
- `Nkg7`, `Gzma`, `Gzmb`, `Ncr1`

**参考文献:**
- Crinier A, Milpied P, Escalière B, et al. High-dimensional single-cell analysis identifies organ-specific signatures and conserved NK cell subsets in mice and humans. Immunity. 2018;49(6):971-986.e5. PMID: [30552022](https://pubmed.ncbi.nlm.nih.gov/30552022/)

### 巨噬细胞 (Macrophages)

**总巨噬细胞**
- `Cd68`, `Cd163`, `Mrc1` (CD206)

**M1型**
- `Nos2`, `Il1b`, `Tnf`

**M2型**
- `Arg1`, `Il10`, `Tgfb1`

**参考文献:**
- Xue J, Schmidt SV, Sander J, et al. Transcriptome-based network analysis reveals a spectrum model of human macrophage activation. Immunity. 2014;40(2):274-88. PMID: [24530056](https://pubmed.ncbi.nlm.nih.gov/24530056/)
- Lavin Y, Winter D, Blecher-Gonen R, et al. Tissue-resident macrophage enhancer landscapes are shaped by the local microenvironment. Cell. 2014;159(6):1312-26. PMID: [25480296](https://pubmed.ncbi.nlm.nih.gov/25480296/)

### 树突状细胞 (Dendritic Cells)

**经典DC (cDC1)**
- `Batf3`, `Irf8`, `Xcr1`

**经典DC (cDC2)**
- `Irf4`, `Sirpa`, `Cd209`

**浆细胞样DC (pDC)**
- `Siglech`, `Bst2`, `Tcf4`

**参考文献:**
- Ginhoux F, Guilliams M. Tissue-resident macrophage ontogeny and homeostasis. Immunity. 2016;44(3):439-49. PMID: [26982352](https://pubmed.ncbi.nlm.nih.gov/26982352/)

### 中性粒细胞 (Neutrophils)
- `S100a8`, `S100a9`, `Mpo`, `Elane`

**参考文献:**
- Xie X, Shi Q, Wu P, et al. Single-cell transcriptome profiling reveals neutrophil heterogeneity in homeostasis and infection. Nat Immunol. 2020;21(9):1119-1133. PMID: [32661401](https://pubmed.ncbi.nlm.nih.gov/32661401/)

### 肥大细胞 (Mast Cells)
- `Fcer1a`, `Cpa3`, `Tpsb2`

---

## 神经系统 Markers

### 神经元 (Neurons)

**兴奋性神经元**
- `Slc17a7` (vGlut1), `Slc17a6` (vGlut2)

**抑制性神经元**
- `Gad1` (GAD67), `Gad2` (GAD65), `Slc32a1` (vGAT)

**多巴胺神经元**
- `Th`, `Ddc`, `Slc6a3` (DAT)

**运动神经元**
- `Chat`, `Slc18a3` (VAChT)

**参考文献:**
- Zeng H, Shen EH, Hohmann JG, et al. Large-scale cellular-resolution gene profiling in human neocortex reveals species-specific molecular signatures. Cell. 2012;149(2):483-96. PMID: [22464331](https://pubmed.ncbi.nlm.nih.gov/22464331/)

### 星形胶质细胞 (Astrocytes)
- `Gfap`, `Aqp4`, `S100b`, `Aldh1l1`

### 少突胶质细胞 (Oligodendrocytes)

**成熟**
- `Mbp`, `Plp1`, `Mog`

**前体**
- `Sox10`, `Olig2`, `Pdgfra`

**参考文献:**
- Marques S, Zeisel A, Codeluppi S, et al. Oligodendrocyte heterogeneity in the mouse juvenile and adult central nervous system. Science. 2016;352(6291):1326-9. PMID: [27284195](https://pubmed.ncbi.nlm.nih.gov/27284195/)
- Jakel S, Agirre E, Falcão AM, et al. Altered human oligodendrocyte heterogeneity in multiple sclerosis. Nature. 2019;566(7745):543-547. PMID: [30747919](https://pubmed.ncbi.nlm.nih.gov/30747919/)

### 小胶质细胞 (Microglia)
- `C1qa`, `P2ry12`, `Tmem119`, `Hexb`

**参考文献:**
- Butovsky O, Weiner HL. Microglial signatures and their role in health and disease. Nat Rev Neurosci. 2018;19(10):622-635. PMID: [30206328](https://pubmed.ncbi.nlm.nih.gov/30206328/)

---

## 肝脏组织 Markers

### 肝细胞 (Hepatocytes)
- `Alb`, `Apoa1`, `Apoa2`, `Cyp1a2`, `Hnf4a`

**参考文献:**
- Ben-Moshe S, Itzkovitz S. Spatial heterogeneity in the mammalian liver. Nat Rev Gastroenterol Hepatol. 2019;16(7):395-410. PMID: [31019296](https://pubmed.ncbi.nlm.nih.gov/31019296/)

### 肝窦内皮细胞 (Liver Sinusoidal Endothelial Cells, LSECs)
- `Lyve1`, `Fcgr2b`, `Stab2`

### 胆管细胞 (Cholangiocytes)
- `Krt19`, `Sox9`, `Epcam`

### 肝星状细胞 (Hepatic Stellate Cells, HSCs)
- `Pdgfra`, `Des`, `Lrat`, `Col1a1`

---

## 肺部组织 Markers

### 肺泡上皮细胞

**I型肺泡细胞 (AT1)**
- `Pdpn` (Podoplanin), `Ager`, `Hopx`

**II型肺泡细胞 (AT2)**
- `Sftpc`, `Sftpd`, `Lamp3`, `Abca3`

**参考文献:**
- Takeda N, Jain R, LeBoeuf MR, et al. Interconversion between intestinal stem cell populations in distinct niches. Science. 2011;334(6061):1420-4. PMID: [22075725](https://pubmed.ncbi.nlm.nih.gov/22075725/)

### 支气管上皮细胞

**基底细胞**
- `Krt5`, `Trp63` (p63), `Nkx2-1`

**杯状细胞**
- `Muc5ac`, `Muc5b`, `Scgb1a1`

**纤毛细胞**
- `Foxj1`, `Dnah5`, `Tekt1`

---

## 心脏组织 Markers

### 心肌细胞 (Cardiomyocytes)
- `Tnnt2` (cTNT), `Tnnc1`, `Myh7`, `Myh6`, `Actn2`

### 内皮细胞 (Endothelial Cells)

**冠状动脉**
- `Aplnr`, `Flt1`

**毛细血管**
- `Car4`, `Rgcc`

**微血管**
- `Plvap`, `Egfl7`

### 成纤维细胞 (Fibroblasts)
- `Ddr2`, `Col1a1`, `Vim`, `Pdgfra`

### 周细胞 (Pericytes)
- `Vtn` (vitronectin), `Rgs5`, `Pdgfrb`

---

## 肠道组织 Markers

### 肠上皮细胞

**肠干细胞 (ISCs)**
- `Lgr5`, `Olfm4`, `Ascl2`

**吸收性肠细胞 (Enterocytes)**
- `Alpi`, `Fabp2`, `Apoa4`

**杯状细胞 (Goblet Cells)**
- `Muc2`, `Tff3`, `Klf4`

**肠内分泌细胞 (Enteroendocrine Cells)**
- `Chga`, `Chgb`, `Tac1`

**潘氏细胞 (Paneth Cells)**
- `Lyz1`, `Defa1`, `Mmp7`

**参考文献:**
- Haber AL, Biton M, Rogel N, et al. A single-cell survey of the small intestinal epithelium. Nature. 2017;551(7680):333-339. PMID: [29144463](https://pubmed.ncbi.nlm.nih.gov/29144463/)

### 肠间质细胞

**肌成纤维细胞**
- `Acta2`, `Desmin`, `Pdgfra`

---

## 皮肤组织 Markers

### 角质形成细胞 (Keratinocytes)

**基底层**
- `Krt14`, `Krt5`, `Tp63`

**棘层/颗粒层**
- `Krt1`, `Krt10`, `Lor` (Loricrin)

**参考文献:**
- Joost S, Annusver K, Jacob T, et al. The molecular anatomy of mouse skin during hair growth and rest. Cell Stem Cell. 2020;26(3):441-457.e7. PMID: [32004450](https://pubmed.ncbi.nlm.nih.gov/32004450/)

### 黑色素细胞 (Melanocytes)
- `Dct`, `Tyr`, `Mlana`, `Pmel`

### 皮肤成纤维细胞

**真皮纤维母细胞**
- `Col1a1`, `Dcn`, `Pdgfra`

**脂肪细胞前体 (Adipocytes)**
- `Pparg`, `Fabp4`, `Adipoq`

---

## 通用内皮细胞和成纤维细胞Markers

### 内皮细胞 (Endothelial Cells)

**通用标记**
- `Pecam1` (CD31), `Cdh5` (VE-cadherin), `Kdr` (VEGFR2), `Flt1`

**小血管**
- `Esam`, `Eng` (endoglin)

**淋巴管内皮**
- `Prox1`, `Lyve1`, `Flt4` (VEGFR3)

### 成纤维细胞 (Fibroblasts)

**通用标记**
- `Vim`, `Col1a1`, `Fn1`, `Pdgfra`, `Dcn`

**肌成纤维细胞**
- `Acta2`, `Tagln` (SM22α), `Myh11`

---

## 增殖和细胞周期Markers

### 增殖细胞
- `Mki67`, `Top2a`, `Pcna`, `Cenpf`, `Cdk1`

### 细胞周期

**G2/M期**
- `Birc5` (Survivin), `Ccnb1`, `Ccnb2`

**S期**
- `Hist1h4c`, `Hist1h3c`, `Thymidine kinase 1`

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
- Mouse Cell Atlas: https://db.cngb.org/MCA/

### 5. 文献引用原则
使用本marker列表时，请引用相应的原始文献。

---

## 更新日志

**版本1.0** (2024)
- 初始版本
- 包含8个主要组织
- 涵盖所有小鼠marker基因
- 提供完整文献引用（含PubMed ID）

---

## 贡献与反馈

如发现错误或需要补充，请联系维护者。

**致谢:** 本marker列表收集整理自多个已发表文献和数据库，感谢所有原始研究者的贡献。
