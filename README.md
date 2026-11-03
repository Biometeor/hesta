# HESTA analysis scripts

人类胚胎时空图谱（HESTA）分析脚本。原始文件来自 `name_modified.zip`，文件名未改，只按分析步骤分到下面六个目录。脚本里的数据路径仍是当时的本地或集群路径。

## 01_histology

组织学切片与空间表达的对应、整合。

| 文件 | 内容 |
| --- | --- |
| `py_he_function_zy.py` | 公共函数：按域取 bin 均值、cell2location 赋细胞标签、空间图和 UMAP、Louvain、scVI 批次整合、marker 排序 |
| `py_he_scripts_zy.ipynb` | 用 cell2location 把单核 RNA 细胞类型映射到空间 cellbin；合并多张切片的器官 bin50 后重新聚类 |
| `R_he_scripts.zy.ipynb` | 用 monocle3 推断单核 RNA 放射状胶质细胞轨迹；计算 bin50 通路得分 |

## 02_spatial_clustering

空间转录组 bin 的邻域聚类。

| 文件 | 内容 |
| --- | --- |
| `sc_sq_clustering_lq.py` | 把 lasso GEM 转成 AnnData，用 scanpy 表达邻域和 squidpy 空间邻域做 Leiden 聚类 |

## 03_pyscenic

pySCENIC 调控子的输入准备和下游打分。

| 文件 | 内容 |
| --- | --- |
| `scanpy_dowstream_pyscenic_bin200.py` | 从 bin200 的 h5ad 导出 CellID、线粒体比例和 celltype |
| `downstream_pyscenic.ipynb` | 读取 `pyscenic.loom`，计算 regulon specificity score，并按器官画 top regulon |

## 04_regulon_modules

调控子热点模块的功能注释和空间分布。

| 文件 | 内容 |
| --- | --- |
| `GO_scenic_hs_module.py` | 用 g:Profiler 对每个 pySCENIC hotspot 模块做 GO 富集 |
| `module_reg_spatialPattern.py` | 用第一主成分概括骨骼肌、肝脏等调控子模块，并映射到空间坐标 |
| `Sankey.ipynb` | 画调控子空间模块到位置、再到器官的桑基图 |

## 05_organ_regulon_activity

跨发育阶段比较某个器官与其余器官的调控子活性（归一化 AUC）。

| 文件 | 内容 |
| --- | --- |
| `brain_boxplot.py` | 脑相关调控子 `DLX1`、`DLX2`、`THRA`、`DMRTA2` |
| `skeletal_muscle_boxplot.py` | `MYF5` 在体节、肌节、骨骼肌中的活性 |
| `liverVSothers_allStages_reg_normAUC.ipynb` | 肝脏调控子 `TFDP1`、`KLF1`、`NR1H2`、`MYBL2` |

## 06_figures

论文图的统计和作图。

| 文件 | 内容 |
| --- | --- |
| `Figure4_cell_count.py` | 按脑区（前脑、中脑、后脑、脊髓）和 marker 统计细胞数与比例 |
| `plot_HeartGO_mesoderm.R` | 心脏中胚层 GO 的计数与校正 p 值点图 |
