#05032023
#01282023 lanqing
# for regulons expressed in diff organs across stages
# boxplots, for MYF5, all stages, each stage 1 organ vs others

import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.interpolate import make_interp_spline
from scipy.interpolate import PchipInterpolator

print(os.listdir('data/'))
# os.mkdir('figures')

def read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3', 'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10'],
                      reg='MYF5(+)',
                      mtx='auc_mtx_celltype.csv',
                      binary_organ = True,):
    df_l = []
    for stage in stages:
        df = pd.read_csv('data/' + stage + '/'+mtx, index_col=0).loc[:, reg].to_frame().reset_index(
            drop=False).rename(columns={'index': 'organ'}).sort_values(['organ', reg])
        df = df.reset_index(drop=True).reset_index(drop=False)
        m = df[reg].max()   #max normalized
        df[reg] = df[reg] / m
        organ_size = df.groupby('organ').size().to_frame().reset_index(drop=False)
        organ_size.columns = ['organ', 'size']
        df = df.merge(organ_size, on='organ').sort_values(['size', reg], ascending=False).copy()
        df = df.sort_values('organ')
        if binary_organ:
            if stage in ['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4',]:
                l = []
                for organ in df.organ:
                    if organ == 'Somite':
                        l += [organ]
                    else:
                        l += ['Other Organs']
            elif stage in ['CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8']:
                l = []
                for organ in df.organ:
                    if organ == 'Myotome':
                        l += [organ]
                    else:
                        l += ['Other Organs']
            elif stage in ['CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3', 'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ]:
                l = []
                for organ in df.organ:
                    if organ == 'Skeletal Muscle':
                        l += [organ]
                    else:
                        l += ['Other Organs']
            df['binary_organ'] = l
        df_l += [df]
    return df_l


# concat all stages into 1 df, with stage col
def concat_auc_mtx_list(df_l=[],
                        stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10']):
    dat = pd.DataFrame()
    for df, stage in zip(df_l, stages[:]):
        df['stage'] = [stage]*len(df)
        dat = pd.concat([dat, df])
    dat = dat.reset_index(drop=True)
    return dat

def plot_auc_mtx(plot,
                 pal = {'Other Organs':'lightgray',  'Somite':'khaki', 'Myotome':'orange', 'Skeletal Muscle':'peru'},
                 d = {'CS12-13_E2S3':'PCW3', 'CS12-13_E2S4':'PCW3','CS14-15_E1S3':'PCW4', 'CS14-15_E1S4':'PCW4', 'CS14-15_E3S1':'PCW5', 'CS14-15_E3S2':'PCW5',
                      'CS17_E1S10':'PCW6', 'CS17_E1S8':'PCW6', 'CS20_E1S7':'PCW7', 'CS20_E1S6':'PCW7', 'CS23_E2S1':'PCW8', 'CS23_E2S10':'PCW8','CS23_E1S1':'PCW8'},
                 reg='MYF5(+)',
                 hue='binary_organ',
                 fig = 'boxplot_SomiteMyotomeSkeletalMuscle_05032023',
                 figsize = (9,4),
                 ):
    sns.set(rc={'figure.figsize':figsize})
    sns.set_style("ticks")
    plot['stage2'] = plot['stage'].map(d)
    sns.boxplot(data=plot.loc[plot[reg]>0,:], x='stage2', y=reg,  hue=hue,
                dodge=True,fliersize=0, linewidth=1. , palette=pal) #fliersize=.2,#hue='organ' # s=2.5  flierprops=flierprops,fliersize=.2, linewidth=1. ,
    sns.despine()
    plt.title('')
    plt.xlabel('')  #organs descending in size
    plt.ylabel('Normalized '+reg+' Activity')
    plt.legend(bbox_to_anchor=(1.1, 1.05))
    # plt.legend().set_visible(False)
    plt.xticks(rotation=30, ha='right')
    sns.despine()
    plt.tight_layout()
    plt.savefig('figures/'+fig+'.pdf', dpi=600)
    plt.savefig('figures/'+fig+'.png', dpi=600)
    plt.show()

# plot control as whole embryo, vertically stack target-organ as duplicates
def stack_duplicate_organ(df, organ=[]):
    print(df.binary_organ.unique())
    df_organ = df.loc[df.binary_organ.isin(organ),:]
    df_organ = df_organ.drop('binary_organ', axis=1)
    df_organ['binary_organ'] = ['Other Organs']*len(df_organ)
    df = pd.concat([df_organ, df], axis=0)
    d = {'Other Organs': 'Whole Embryo'}
    for i in organ:
        d[i] = i
    df['binary_organ'] = df.binary_organ.map(d)
    return df

#%%%%%% CS19_E2S2,3 does not contain Myotome
# each stage 2 chips

#%plot binary organ for all stages
df_l = read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8', 'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ],
                        reg='MYF5(+)',
                        mtx='auc_mtx_celltype.csv',
                        binary_organ=True)
plot = concat_auc_mtx_list(df_l,
                           stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ])
plot_auc_mtx(plot, hue='binary_organ', fig='boxplot_SomiteMyotomeSkeletalMuscle_05032023')

#%plot all organs for each stage
df_l = read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ],
                        reg='MYF5(+)',
                        mtx='auc_mtx_celltype.csv',
                        binary_organ=False)

plot = concat_auc_mtx_list(df_l,
                           stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ])

pal = {'Other Organs':'lightgray',  'Somite':'khaki', 'Myotome':'orange', 'Skeletal Muscle':'peru'}
for i in set(plot.organ.tolist()):
    if i not in pal:
        pal[i] = 'lightgray'

plot_auc_mtx(plot, hue='organ', pal=None, figsize=(8,6), fig='test') #non-skippable step, to add stage2 col in plot df
for i in ['PCW3', 'PCW4', 'PCW5', 'PCW6', 'PCW7', 'PCW8']:
    plot_auc_mtx(plot.loc[plot.stage2==i,:], hue='organ', pal=pal, figsize=(8, 6), fig=str(i)+'_all_organ_05032023')


#% plot whole embryo as control
reg = 'MYF5(+)'
stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ]
plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
pal = {'Whole Embryo': 'lightgray', 'Somite': 'khaki', 'Myotome': 'orange', 'Skeletal Muscle': 'peru'}
plot = stack_duplicate_organ(plot, ['Somite', 'Myotome', 'Skeletal Muscle'])
plot_auc_mtx(plot,
             reg=reg,
             hue='binary_organ',
             fig=reg+'boxplot_SkeletalMuscle_embryo_ctrl_05052023',
             figsize=(9, 4),
             pal=pal,
                     )

#% plot p value
from scipy import stats
pcw2organ = {'PCW3':'Somite',
             'PCW4':'Somite',
             'PCW5':'Myotome',
             'PCW6':'Myotome',
             'PCW7':'Skeletal Muscle',
             'PCW8':'Skeletal Muscle'}
stagei = []
organi = []
pi = []
for i in ['PCW3', 'PCW4','PCW5','PCW6','PCW7','PCW8']:
    dat = plot.loc[plot.stage2==i,:]
    dat1 = dat.loc[dat.binary_organ=='Whole Embryo', :]
    dat2 = dat.loc[dat.binary_organ==pcw2organ[i], :]
    pi.append(stats.mannwhitneyu(dat1[reg], dat2[reg]).pvalue)
    organi.append(pcw2organ[i])
    stagei.append(i)

pd.DataFrame({'stage':stagei, 'organ':organi, 'pvalue':pi})
#"U = 0 " means that all your values in one sample are greater compared to all the values in the other sample. " p value =0.000 " means pValue<0.0005.



#**************
# 12222023 cs stage plotting
#**************
#%%%%%% CS19_E2S2,3 does not contain Myotome
# each stage 2 chips

#%plot binary organ for all stages
df_l = read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ],
                        reg='MYF5(+)',
                        mtx='auc_mtx_celltype.csv',
                        binary_organ=True)
plot = concat_auc_mtx_list(df_l,
                           stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ])
plot_auc_mtx(plot, hue='binary_organ', fig='boxplot_SomiteMyotomeSkeletalMuscle_12282023',
             d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                'CS14-15_E3S2': 'CS14-15',
                'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS18_E1S3':'CS18','CS19_E2S3': 'CS19', 'CS19_E2S2': 'CS19',
                        'CS20_E1S7': 'CS20','CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                'CS23_E1S1': 'CS23'}
             )

#%plot all organs for each stage
df_l = read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ],
                        reg='MYF5(+)',
                        mtx='auc_mtx_celltype.csv',
                        binary_organ=False)

plot = concat_auc_mtx_list(df_l,
                           stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ])

pal = {'Other Organs':'lightgray',  'Somite':'khaki', 'Myotome':'orange', 'Skeletal Muscle':'peru'}
for i in set(plot.organ.tolist()):
    if i not in pal:
        pal[i] = 'lightgray'

plot_auc_mtx(plot, hue='organ', pal=None, figsize=(8,6), fig='test',
             d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                'CS14-15_E3S2': 'CS14-15',
                'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS18_E1S3':'CS18','CS19_E2S3': 'CS19', 'CS19_E2S2': 'CS19','CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                'CS23_E1S1': 'CS23'}
             ) #non-skippable step, to add stage2 col in plot df
for i in ['CS12-13', 'CS14-15', 'CS17', 'CS18', 'CS19', 'CS20', 'CS23', ]:
    plot_auc_mtx(plot.loc[plot.stage2==i,:], hue='organ', pal=pal, figsize=(8, 6), fig=str(i)+'_all_organ_12282023',
                 d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                    'CS14-15_E3S2': 'CS14-15',
                    'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS18_E1S3':'CS18','CS19_E2S3': 'CS19', 'CS19_E2S2': 'CS19','CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                    'CS23_E1S1': 'CS23'}
                 )


#% plot whole embryo as control
reg = 'MYF5(+)'
stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS18_E1S3','CS19_E2S2', 'CS19_E2S3', 'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ]
plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
pal = {'Whole Embryo': 'lightgray', 'Somite': 'khaki', 'Myotome': 'orange', 'Skeletal Muscle': 'peru'}
plot = stack_duplicate_organ(plot, ['Somite', 'Myotome', 'Skeletal Muscle'])
plot_auc_mtx(plot,
             reg=reg,
             hue='binary_organ',
             fig=reg+'boxplot_SkeletalMuscle_embryo_ctrl_12282023',
             figsize=(9, 4),
             pal=pal,
             d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                'CS14-15_E3S2': 'CS14-15',
                'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS18_E1S3':'CS18','CS19_E2S3': 'CS19', 'CS19_E2S2': 'CS19','CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                'CS23_E1S1': 'CS23'}
                     )




#**************
# 01232024 somite/myotome/skeletal muscle plotting
#**************
#%%%%%% CS19_E2S2,3 does not contain Myotome
# each stage 2 chips

#-------print, search for related organ v.s. stage
#%plot binary organ for all stages
df_l = read_auc_mtx_list(stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ],
                        reg='MYF5(+)',
                        mtx='auc_mtx_celltype.csv',
                        binary_organ=True)

stages = ['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS19_E2S2', 'CS19_E2S3', 'CS18_E1S3','CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ]
organs = ['Somite', 'Myotome', 'Skeletal Muscle']
d_organ = {}
for df, stage in zip(df_l, stages):
    d_organ[stage] = df.binary_organ.unique()[1]
    # print('|------>', stage, df.binary_organ.unique())
d_organ ={'CS12-13_E2S3': 'Somite',
         'CS12-13_E2S4': 'Somite',
         'CS14-15_E1S3': 'Somite',
         'CS14-15_E1S4': 'Somite',
         'CS14-15_E3S1': 'Myotome',
         'CS14-15_E3S2': 'Myotome',
         'CS17_E1S10': 'Myotome',
         'CS17_E1S8': 'Myotome',
         'CS19_E2S2': 'Skeletal Muscle',
         'CS19_E2S3': 'Skeletal Muscle',
         'CS18_E1S3': 'Skeletal Muscle',
         'CS20_E1S7': 'Skeletal Muscle',
         'CS20_E1S6': 'Skeletal Muscle',
         'CS23_E2S1': 'Skeletal Muscle',
         'CS23_E2S10': 'Skeletal Muscle'}


#% plot whole embryo as control
reg = 'MYF5(+)'
stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS17_E1S10', 'CS17_E1S8','CS18_E1S3','CS19_E2S2', 'CS19_E2S3', 'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E2S10' ]
plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
pal = {'Whole Embryo': 'lightgray', 'Somite': 'khaki', 'Myotome': 'orange', 'Skeletal Muscle': 'peru'}
plot = stack_duplicate_organ(plot, ['Somite', 'Myotome', 'Skeletal Muscle'])
plot_auc_mtx(plot,
             reg=reg,
             hue='binary_organ',
             fig=reg+'boxplot_SkeletalMuscle_embryo_ctrl_01232024',
             figsize=(9, 4),
             pal=pal,
             d=d_organ
                     )