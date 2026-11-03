# 02012023 lanqing
# draw spatial pattern of regulon module by 1stPC

import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
from anndata import AnnData
# from sklearn.decomposition import PCA
import sklearn.decomposition

os.getcwd()
os.listdir('csv/PCW3')


#----------------------skeletal muscel reg module---------------------
# PCW3, "['TEAD4(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)'] not in index"
# PCW456, 'TEAD4(+)', not in index
reg_l = ['MYF5(+)', 'TEAD4(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)', ]
print(reg_l)

# scenic info
# f_final_loom = 'h5ad/pyscenic.loom'
# lf = lp.connect( f_final_loom, mode='r', validate=False )
# auc_mtx = pd.DataFrame( lf.ca.RegulonsAUC, index=lf.ca.CellID).loc[:, reg_l]
# auc_mtx = auc_mtx.to_csv('auc_mtx.csv')
# print(auc_mtx)

# auc_mtx = pd.read_csv('csv/PCW3/auc_mtx.csv', index_col=0)
# X = auc_mtx.loc[:, 'MYF5(+)']
# d = {}
# for i in ['TEAD4(+)', 'MYF6(+)','MYOG(+)','MYOD1(+)',]:
#     d[i] = [0]*len(X)
# tmp = pd.concat([X, pd.DataFrame(d)], axis=1).fillna(0)

# auc_mtx = pd.read_csv('csv/PCW4/auc_mtx.csv', index_col=0)
# # for i in reg_l:
# #     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

# auc_mtx = pd.read_csv('csv/PCW5/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]


# auc_mtx = pd.read_csv('csv/PCW6/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

# auc_mtx = pd.read_csv('csv/CS20_E1S7/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

# auc_mtx = pd.read_csv('csv/CS23_E2S1/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0

df = pd.DataFrame({'module': v.ravel()}, index=auc_mtx.index.tolist())
df.to_csv('csv/CS23_E2S1/pc1_skletal_muscle_reg.csv')


def df2coord(df):
    return np.array(list(df.index.str.split('x')), dtype=np.float32)



#--------------------------------liver auc_matrix reg module

# only present in PCW7 8(use 1)
reg_l = ['KLF1(+)', 'NR1H2(+)', 'MYBL2(+)',]
print(reg_l)

# scenic info
# f_final_loom = 'h5ad/pyscenic.loom'
# lf = lp.connect( f_final_loom, mode='r', validate=False )
# auc_mtx = pd.DataFrame( lf.ca.RegulonsAUC, index=lf.ca.CellID).loc[:, reg_l]
# auc_mtx = auc_mtx.to_csv('auc_mtx.csv')
# print(auc_mtx)

# auc_mtx = pd.read_csv('csv/PCW3/auc_mtx.csv', index_col=0)
# X = auc_mtx.loc[:, 'MYF5(+)']
# d = {}
# for i in ['TEAD4(+)', 'MYF6(+)','MYOG(+)','MYOD1(+)',]:
#     d[i] = [0]*len(X)
# tmp = pd.concat([X, pd.DataFrame(d)], axis=1).fillna(0)

# auc_mtx = pd.read_csv('csv/PCW4/auc_mtx.csv', index_col=0)
# # for i in reg_l:
# #     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

# auc_mtx = pd.read_csv('csv/PCW5/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]


# auc_mtx = pd.read_csv('csv/PCW6/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, ['MYF5(+)', 'MYF6(+)', 'MYOG(+)', 'MYOD1(+)']]

# auc_mtx = pd.read_csv('csv/CS20_E1S7/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

auc_mtx = pd.read_csv('csv/CS23_E2S1/auc_mtx.csv', index_col=0)
for i in reg_l:
    print(i, i in auc_mtx.columns)
X = auc_mtx.loc[:, reg_l]

#02152023 new PCW6-CS19_E2S3 chip in liver
auc_mtx = pd.read_csv('csv/CS19_E2S3/auc_mtx.csv', index_col=0)
for i in reg_l:
    print(i, i in auc_mtx.columns)
# KLF1(+) True
# NR1H2(+) False
# MYBL2(+) True
reg_l = ['KLF1(+)',  'MYBL2(+)',]
X = auc_mtx.loc[:, reg_l]


pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0

df = pd.DataFrame({'module': v.ravel()}, index=auc_mtx.index.tolist())
df.to_csv('csv/CS19_E2S3/pc1_liver_reg.csv')

# draw reg module pattern by scanpy
def df2coord(df):
    return np.array(list(df.index.str.split('x')), dtype=np.float32)

ad = AnnData(df, dtype=np.float32, obsm={'spatial': df2coord(df)})
sc.pl.spatial(ad, color='module', spot_size=50, show=False,cmap='viridis', save='_CS19_E2S3_pc1_liver_2reg.pdf')

#-----------------------------------------------------------------------------




#--------------------------------heart auc_matrix reg module

# only present in PCW345678(8-1)
reg_l = ['ESRRG(+)',]
print(reg_l)

# scenic info
# f_final_loom = 'h5ad/pyscenic.loom'
# lf = lp.connect( f_final_loom, mode='r', validate=False )
# auc_mtx = pd.DataFrame( lf.ca.RegulonsAUC, index=lf.ca.CellID).loc[:, reg_l]
# auc_mtx = auc_mtx.to_csv('auc_mtx.csv')
# print(auc_mtx)

# auc_mtx = pd.read_csv('csv/PCW3/auc_mtx.csv', index_col=0)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/PCW4/auc_mtx.csv', index_col=0)
# # for i in reg_l:
# #     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/PCW5/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]


# auc_mtx = pd.read_csv('csv/PCW6/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/CS20_E1S7/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

auc_mtx = pd.read_csv('csv/CS23_E2S1/auc_mtx.csv', index_col=0)
for i in reg_l:
    print(i, i in auc_mtx.columns)
X = auc_mtx.loc[:, reg_l]

pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0

df = pd.DataFrame({'module': v.ravel()}, index=auc_mtx.index.tolist())
df.to_csv('csv/CS23_E2S1/pc1_heart_reg.csv')
#-----------------------------------------------------------------------------





#--------------------------------brain auc_matrix reg module
# only present in PCW78(8-1)
reg_l = ['DLX1(+)',
'DLX2(+)',
'THRA(+)',
'DMRTA2(+)',]
print(reg_l)

# scenic info
# f_final_loom = 'h5ad/pyscenic.loom'
# lf = lp.connect( f_final_loom, mode='r', validate=False )
# auc_mtx = pd.DataFrame( lf.ca.RegulonsAUC, index=lf.ca.CellID).loc[:, reg_l]
# auc_mtx = auc_mtx.to_csv('auc_mtx.csv')
# print(auc_mtx)

# auc_mtx = pd.read_csv('csv/PCW3/auc_mtx.csv', index_col=0)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/PCW4/auc_mtx.csv', index_col=0)
# # for i in reg_l:
# #     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/PCW5/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]


# auc_mtx = pd.read_csv('csv/PCW6/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

# auc_mtx = pd.read_csv('csv/CS20_E1S7/auc_mtx.csv', index_col=0)
# for i in reg_l:
#     print(i, i in auc_mtx.columns)
# X = auc_mtx.loc[:, reg_l]

auc_mtx = pd.read_csv('csv/CS23_E2S1/auc_mtx.csv', index_col=0)
for i in reg_l:
    print(i, i in auc_mtx.columns)
X = auc_mtx.loc[:, reg_l]

pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0

df = pd.DataFrame({'module': v.ravel()}, index=auc_mtx.index.tolist())
df.to_csv('csv/CS23_E2S1/pc1_brain_reg.csv')
#-----------------------------------------------------------------------------







ad = anndata.AnnData(df, dtype=np.float32, obsm={'spatial': df2coord(df)})
sc.pl.spatial(ad, color='module')


import sys
sys.path.append(r"D:\app\PyCharm 2021.3.3\plugins\")


#-------------TX 1stPC spatial pattersn, 4 regs in somite/myotome/skeletal muscle 02072023
# PCW34567, PCW8-12
os.listdir('csv/CS23_E2S10')
df = pd.read_csv('csv/CS23_E2S10/PCW8_normTX_MYF56MYOGD1_4reg.csv', index_col=0)
X = np.array(df)
pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0
df = pd.DataFrame({'module': v.ravel()}, index=df.index.tolist())
df.to_csv('csv/CS23_E2S10/pc1_skletal_muscle_tx.csv')
#---------*************** correction, use CS23_E2S1 for tx 1stPC skeletal muscle 04202023
# first read h5ad CS23_E2S1 to get the normalized TX 4 cols
os.listdir('h5ad/')
ad = sc.read('h5ad/CS23_E2S1_bin50_bin200.h5ad')
ad.X = ad.raw.X
ad = ad[:,list(ad.var_names.isin(['MYF5', 'MYF6', 'MYOG', 'MYOD1']))]  #41455 × 4
mtx = pd.DataFrame(ad.X)
mtx.index = ad.obs_names.tolist()
mtx.columns = ad.var_names.tolist()
mtx.to_csv('csv/CS23_E2S1/PCW8_normTX_MYF56MYOGD1_4reg.csv')

os.chdir(r'D:\work\project\hg_embryo\notebooks\scenic_dynamic_change_01122023')
os.listdir('csv/CS23_E2S1')
df = pd.read_csv('csv/CS23_E2S1/PCW8_normTX_MYF56MYOGD1_4reg.csv', index_col=0)
X = np.array(df)
pca = sklearn.decomposition.PCA(n_components=1)
v = pca.fit_transform(X)
v[v<0] = 0
df = pd.DataFrame({'module': v.ravel()}, index=df.index.tolist())
df.to_csv('csv/CS23_E2S1/pc1_skletal_muscle_tx.csv')