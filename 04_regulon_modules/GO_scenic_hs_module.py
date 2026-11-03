# 0220204 laning 
#01082024 lanqing
# GO on scenic hotspot module
# first test regulon genes, if not working, test regulon target genes
import numpy as np, pandas as pd
from gprofiler import GProfiler
from collections import Counter

#%%%%%%%%%%%%%%%%%%%
# print GO for each regulon module
df = pd.read_csv('csv/CS18_E1S3_bin50_pySCENIC_module_regulon_list_highResolution.csv')
df.columns = ['gene_id', 'cluster']
df['gene_id'] = df.gene_id.str[:-3]
l = df.cluster.unique().tolist()
l.sort()
# l = l[1:]
for i in l:
	genes = df.loc[df.cluster==i,'gene_id'].tolist()
	# https://pypi.org/project/gprofiler-official/#description
	gp = GProfiler(return_dataframe=True)
	res = gp.profile(organism='hsapiens',
					 query=genes, no_evidences=False )
	res.to_csv('result/GO_SCENICmodule_'+str(i)+'.csv', index=False)

#%%%%%%%%%%%%%%%%%%%
# get bin200 coordinates for each module
df = pd.read_csv('csv/CS19_E2S3_modules_scores.csv', index_col=0)
df.loc[:,df.columns[0]].describe()
np.mean(df.loc[:,df.columns[0]]>df.loc[:,df.columns[0]].quantile(.9)) #0.10001802667948564

for i in df.columns:
	bl = list(df.loc[:,i] > df.loc[:,i].quantile(.9))
	df.loc[:,i] = bl

#----------03012024 check if CS18 module 15 is really empty with GO
genes = ['ZNF358', 'MXI1', 'THAP11']  # module 15
genes = ['NFYB', 'YY1', 'ELF2', 'MAZ',] # module 17, looks like module 15 in heatmap
genes = ['ZNF358', 'MXI1', 'THAP11', 'NFYB', 'YY1', 'ELF2', 'MAZ',]
gp = GProfiler(return_dataframe=True)
res = gp.profile(organism='hsapiens',
				 query=genes, no_evidences=False )
res  #empty
res.to_csv('result/GO_SCENICmodule_15_17.csv', index=False)


# use module 16 as postive ctrl
genes = ['JUND', 'SETDB1', 'E2F4', 'USF2', 'GTF2B', 'JUN']  # module 16
gp = GProfiler(return_dataframe=True)
res = gp.profile(organism='hsapiens',
				 query=genes, no_evidences=False )
res