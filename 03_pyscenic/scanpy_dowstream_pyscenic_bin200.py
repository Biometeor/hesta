#10202022 lanqing
# use py38 env for scanpy

import os, sys
#import numpy as np
import pandas as pd
import scanpy as sc
#import loompy as lp

wdir = '/project/hg_embryo_pyscenic_raw/CS20_E1S6/'
os.chdir(wdir)
ad_path = '/h5ad/CS20_E1S6_bin200.h5ad'
name = 'CS20_E1S6'

for i in ['csv/', 'h5ad/']:
    if not os.path.exists(i):
        os.mkdir(i)

# house-keeping for scanpy
sc.logging.print_versions()
sc.set_figure_params(facecolor="white", figsize=(8, 8), dpi=150, fontsize=10, dpi_save=600)
sc.settings.verbosity = 3


# scenic info

# create a dictionary of regulons:
# load annotated anndata
ad = sc.read(ad_path)
print(ad)

df = pd.DataFrame({'CellID':ad.obs_names.tolist(),'Percent_mito':ad.obs.pct_counts_mt.tolist(),'celltype':ad.obs.celltype.tolist()})

df.to_csv('csv/CellID__Percent_mito__celltype.csv', index=False)
print('|------> saved meta of CellID__Percent_mito__celltype.csv\n', df)
print('|------> # of organs in', name, len(ad.obs.celltype.unique()))



