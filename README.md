# HESTA analysis scripts

Analysis scripts for HESTA, a human embryo spatiotemporal atlas. File names are unchanged and the scripts are grouped into six directories by analysis step. Paths inside the scripts still point to the original local or cluster locations.

## 01_histology

Registration and integration of histology with spatial expression.

| File | Description |
| --- | --- |
| `py_he_function_zy.py` | Shared functions: per-domain bin means, cell2location cell-type labels, spatial and UMAP plots, Louvain clustering, scVI batch integration, and marker ranking |
| `py_he_scripts_zy.ipynb` | Map snRNA cell types onto spatial cell bins with cell2location, then merge organ bin50 data across sections and recluster |
| `R_he_scripts.zy.ipynb` | Infer radial glial cell trajectories from snRNA with monocle3, and calculate bin50 pathway scores |

## 02_spatial_clustering

Neighborhood clustering of spatial transcriptomic bins.

| File | Description |
| --- | --- |
| `sc_sq_clustering_lq.py` | Convert a lasso GEM file to AnnData and run Leiden clustering on scanpy expression neighbors and squidpy spatial neighbors |

## 03_pyscenic

Input preparation and downstream scoring for pySCENIC regulons.

| File | Description |
| --- | --- |
| `scanpy_dowstream_pyscenic_bin200.py` | Export CellID, mitochondrial fraction, and cell type from a bin200 h5ad file |
| `downstream_pyscenic.ipynb` | Read `pyscenic.loom`, calculate regulon specificity scores, and plot the top regulons by organ |

## 04_regulon_modules

Functional annotation and spatial distribution of regulon hotspot modules.

| File | Description |
| --- | --- |
| `GO_scenic_hs_module.py` | Run g:Profiler GO enrichment for each pySCENIC hotspot module |
| `module_reg_spatialPattern.py` | Summarize skeletal-muscle, liver, and other regulon modules with the first principal component and map them onto spatial coordinates |
| `Sankey.ipynb` | Draw a Sankey diagram from regulon spatial modules to locations and then to organs |

## 05_organ_regulon_activity

Compare regulon activity in one organ with the other organs across developmental stages, using normalized AUC.

| File | Description |
| --- | --- |
| `brain_boxplot.py` | Brain-associated regulons `DLX1`, `DLX2`, `THRA`, and `DMRTA2` |
| `skeletal_muscle_boxplot.py` | `MYF5` activity in somite, myotome, and skeletal muscle |
| `liverVSothers_allStages_reg_normAUC.ipynb` | Liver regulons `TFDP1`, `KLF1`, `NR1H2`, and `MYBL2` |

## 06_figures

Statistics and plots used for the paper.

| File | Description |
| --- | --- |
| `Figure4_cell_count.py` | Count cells and calculate proportions by brain region (forebrain, midbrain, hindbrain, and spinal cord) and marker |
| `plot_HeartGO_mesoderm.R` | Dot plot of heart mesoderm GO term counts and adjusted p-values |

## License

This repository is released under the [MIT License](LICENSE).
