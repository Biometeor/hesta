# load libraries
import os
import pandas as pd
import numpy as np
import scanpy as sc
# import scanorama
import squidpy as sq
from anndata import AnnData
import seaborn as sns
import matplotlib.pyplot as plt


# helper functions
def lasso2df(lasso_path):
    # transform 1 lasso.gem to XxY indexed dataFrame.
    lasso = pd.read_table(lasso_path)
    lasso["XxY"] = lasso["x"].astype(str) + "x" + lasso["y"].astype(str)
    lasso_table = pd.pivot_table(lasso, index=["XxY"], columns=["geneID"], values="MIDCounts", aggfunc=np.sum, fill_value=0)
    return lasso_table

def df2coord(df):
    # lanqing
    # transform the XxY index of 1 dataframe to a np.array of [x, y]
    # to further convert into df: pd.DataFrame(np.array, columns=['x', 'y']
    return np.array(list(df.index.str.split('x')), dtype=np.float32)


# house-keeping
# set working dir
wdir = 'project/hg_embryo/'
os.chdir(wdir)
# input_paths
lasso_path = 'lasso/'
# output_paths, scanpy saves figures in folder of figures (default)
res_path = 'figures/'
if not os.path.exists(res_path):
    os.makedirs(res_path)
# the file that will store the scanpy anndata analysis results
h5ad_path = 'h5ad/'
if not os.path.exists(h5ad_path):
    os.makedirs(h5ad_path)


# house-keeping for scanpy
sc.logging.print_versions()
sc.set_figure_params(facecolor="white", figsize=(8, 8), dpi=150, fontsize=10, dpi_save=600)
sc.settings.verbosity = 3

# import lasso.gem into anndata
lasso_l = os.listdir(lasso_path)
lasso_name = lasso_l[0][:-10]
df = lasso2df(lasso_path + lasso_l[0])
ad = AnnData(df, dtype=np.float32, obsm={'spatial':df2coord(df)})

ad.var_names_make_unique()
ad.var["mt"] = ad.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True)
ad

# minimal filtering
sc.pp.filter_genes(ad, min_cells=1)

# normalization
sc.pp.normalize_total(ad)
sc.pp.log1p(ad)
# sc.pp.highly_variable_genes(ad, flavor="seurat", n_top_genes=2000)

ad.raw = ad
sc.pp.scale(ad)
sc.pp.pca(ad)

# save the result
ad.write(h5ad_path + lasso_name + '.h5ad')

# expression/spatial neighborhood graphs
sc.pp.neighbors(ad, n_neighbors=30)
# ad.obsp['connectivities'].data #floats 0-1
conn = ad.obsp['connectivities'].copy()
# binary 0/1
conn.data[conn.data > 0] = 1
# squidpy neighbor
sq.gr.spatial_neighbors(ad, coord_type='generic', n_neighs=8)
# ad.obsp['spatial_connectivities'].data # sparse 1.0
# CSR(Compressed Sparse Row format) sparse matrix
adj = conn + ad.obsp['spatial_connectivities'] #(1082, 1082) max 2.0 min 0.0
# binary 1.0/0.0 again
adj.data[adj.data > 0] = 1

# leiden clustering
sc.tl.umap(ad)  # clustering on umap coordinates

resolution = 2.0  # could be a list to loop through
prefix = "leiden_" + str(resolution)

# sc.tl.leiden(ad, adjacency=ad.obsp['connectivities'], resolution=resolution, key_added=prefix)  # 'leiden_2.0', the cluster labels (adata.obs, categorical)
sc.tl.leiden(ad, adjacency=adj, resolution=resolution, key_added=prefix)  # 'leiden_2.0', the cluster labels (adata.obs, categorical)
sc.pl.spatial(ad, color=prefix, spot_size=50, show=False, save=lasso_name+prefix+'_spatial_cluster.pdf')

# save the result, again
ad.write(h5ad_path + lasso_name + '.h5ad')
ad
