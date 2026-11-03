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

############# brain PCW78
regs = ['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
stages=['CS12-13_E2S3', 'CS12-13_E2S4', 'CS14-15_E1S3', 'CS14-15_E1S4', 'CS14-15_E3S1', 'CS14-15_E3S2', 'CS19_E2S3', 'CS19_E2S2', 'CS17_E1S10', 'CS17_E1S8', 'CS18_E1S3',  'CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']

# check reg existence
for stage in stages:
    df = pd.read_csv('data/' + stage + '/auc_mtx_celltype.csv', index_col=0)
    for reg in regs:
        if reg not in df.columns:
            print('|------> not found', reg, stage)

def read_auc_mtx_list(stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1'],
                      reg='',
                      mtx='auc_mtx_celltype.csv',
                      binary_organ = True,):
    df_l = []
    for stage in stages:
        df = pd.read_csv('data/' + stage + '/'+mtx, index_col=0)
        print(reg, stage)
        if reg not in df.columns:
            print('|------> not found', reg, stage)
            continue
        df = df.loc[:, reg].to_frame().reset_index(
            drop=False).rename(columns={'index': 'organ'}).sort_values(['organ', reg])
        df = df.reset_index(drop=True).reset_index(drop=False)
        m = df[reg].max()
        df[reg] = df[reg] / m
        organ_size = df.groupby('organ').size().to_frame().reset_index(drop=False)
        organ_size.columns = ['organ', 'size']
        df = df.merge(organ_size, on='organ').sort_values(['size', reg], ascending=False).copy()
        df = df.sort_values('organ')
        if binary_organ:
            l = []
            for organ in df.organ:
                if organ == 'Brain':
                    l += [organ]
                else:
                    l += ['Other Organs']
            df['binary_organ'] = l
        df_l += [df]
    return df_l


# concat all stages into 1 df, with stage col
def concat_auc_mtx_list(df_l=[],
                        stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']):
    dat = pd.DataFrame()
    for df, stage in zip(df_l, stages[:]):
        df['stage'] = [stage] * len(df)
        dat = pd.concat([dat, df])
    dat = dat.reset_index(drop=True)
    return dat

def plot_auc_mtx(plot,
                 pal={'Other Organs': 'lightgray', 'Brain':'skyblue'},
                 d={'CS12-13_E2S3': 'PCW3', 'CS12-13_E2S4': 'PCW3', 'CS14-15_E1S3': 'PCW4', 'CS14-15_E1S4': 'PCW4', 'CS14-15_E3S1': 'PCW5', 'CS14-15_E3S2': 'PCW5',
                    'CS17_E1S10': 'PCW6', 'CS17_E1S8': 'PCW6', 'CS20_E1S7': 'PCW7', 'CS20_E1S6': 'PCW7', 'CS23_E2S1': 'PCW8', 'CS23_E2S10': 'PCW8',
                    'CS23_E1S1':'PCW8'},
                 reg='',
                 hue='binary_organ',
                 fig='boxplot_Brain_05032023',
                 figsize=(9, 4),
                 ):
    sns.set(rc={'figure.figsize': figsize})
    sns.set_style("ticks")
    plot['stage2'] = plot['stage'].map(d)
    sns.boxplot(data=plot.loc[plot[reg] > 0, :], x='stage2', y=reg, hue=hue,
                dodge=True, linewidth=1., fliersize=0, #, fliersize=.2
                palette=pal)  # hue='organ' # s=2.5  flierprops=flierprops,fliersize=.2, linewidth=1. ,
    sns.despine()
    plt.title('')
    plt.xlabel('')  # organs descending in size
    plt.ylabel('Normalized ' + reg + ' Activity')
    plt.legend(bbox_to_anchor=(1.1, 1.05))
    # plt.legend().set_visible(False)
    plt.xticks(rotation=30, ha='right')
    sns.despine()
    plt.tight_layout()
    plt.savefig('figures/' + fig + '.pdf', dpi=600)
    plt.savefig('figures/' + fig + '.png', dpi=600)
    plt.show()

# plot control as whole embryo, vertically stack target-organ as duplicates
def stack_duplicate_organ(df, organ=''):
    print(df.binary_organ.unique())
    df_organ = df.loc[df.binary_organ==organ,:]
    df_organ = df_organ.drop('binary_organ', axis=1)
    df_organ['binary_organ'] = ['Other Organs']*len(df_organ)
    df = pd.concat([df_organ, df], axis=0)
    df['binary_organ'] = df.binary_organ.map({'Other Organs':'Whole Embryo', organ:organ})
    return df


# analysis
#['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
#%plot binary organ for all stages
for reg in regs:
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg))
    plot_auc_mtx(plot,
                     pal={'Other Organs': 'lightgray', 'Brain':'skyblue'},
                     d={'CS12-13_E2S3': 'PCW3', 'CS12-13_E2S4': 'PCW3', 'CS14-15_E1S3': 'PCW4', 'CS14-15_E1S4': 'PCW4', 'CS14-15_E3S1': 'PCW5', 'CS14-15_E3S2': 'PCW5',
                        'CS17_E1S10': 'PCW6', 'CS17_E1S8': 'PCW6', 'CS20_E1S7': 'PCW7', 'CS20_E1S6': 'PCW7', 'CS23_E2S1': 'PCW8', 'CS23_E2S10': 'PCW8',
                        'CS23_E1S1':'PCW8'},
                     reg=reg,
                     hue='binary_organ',
                     fig=reg+'boxplot_Brain_05032023',
                     figsize=(6, 6),
                     )

#%plot all organs for each stage
for reg in regs:
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, binary_organ=False))
    pal = {'Other Organs': 'lightgray', 'Brain':'skyblue'}
    for i in set(plot.organ.tolist()):
        if i not in pal:
            pal[i] = 'lightgray'
    plot_auc_mtx(plot,
                 hue='organ',
                 pal=None,
                 reg=reg,
                 figsize=(6, 6),
                 fig='test') #non-skippable step, to add stage2 col in plot df
    for i in ['PCW7', 'PCW8']:
        plot_auc_mtx(plot.loc[plot.stage2==i,:],
                     hue='organ',
                     reg=reg,
                     pal=pal,
                     figsize=(6, 6),
                     fig=str(reg)+str(i)+'_brain_all_organ_05032023')

#% plot whole embryo as control
regs = ['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
for reg in regs:
    stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
    pal = {'Whole Embryo': 'lightgray', 'Brain': 'skyblue'}
    plot = stack_duplicate_organ(plot, 'Brain')
    plot_auc_mtx(plot,
                 reg=reg,
                 hue='binary_organ',
                 fig=reg+'boxplot_Brain_embryo_ctrl_05052023',
                 figsize=(6, 6),
                 pal=pal
                         )


#% plot p value
from scipy import stats
stagei = []
organi = []
regi = []
pi = []
regs = ['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
pcw2organ = {'PCW7':'Brain',
             'PCW8':'Brain'}
for reg in regs:
    stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
    pal = {'Whole Embryo': 'lightgray', 'Brain': 'skyblue'}
    plot = stack_duplicate_organ(plot, 'Brain')
    plot_auc_mtx(plot,
                 reg=reg,
                 hue='binary_organ',
                 fig=reg+'boxplot_Brain_embryo_ctrl_05052023',
                 figsize=(6, 6),
                 pal=pal
                         )
    for i in ['PCW7', 'PCW8']:
        dat = plot.loc[plot.stage2==i,:]
        dat1 = dat.loc[dat.binary_organ=='Whole Embryo', :]
        dat2 = dat.loc[dat.binary_organ==pcw2organ[i], :]
        pi.append(stats.mannwhitneyu(dat1[reg], dat2[reg]).pvalue)
        organi.append(pcw2organ[i])
        stagei.append(i)
        regi.append(reg)

pd.DataFrame({'stage':stagei, 'organ':organi, 'regulon':regi, 'pvalue':pi})
#"U =


#------
# 122123 CS stage plots
#------
# analysis
#['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
#%plot binary organ for all stages
for reg in regs:
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg))
    plot_auc_mtx(plot,
                     pal={'Other Organs': 'lightgray', 'Brain':'skyblue'},
                     d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15', 'CS14-15_E3S2': 'CS14-15',
                        'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                        'CS23_E1S1':'CS23'},
                     reg=reg,
                     hue='binary_organ',
                     fig=reg+'boxplot_Brain_12212023',
                     figsize=(6, 6),
                     )

#%plot all organs for each stage
for reg in regs:
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, binary_organ=False))
    pal = {'Other Organs': 'lightgray', 'Brain':'skyblue'}
    for i in set(plot.organ.tolist()):
        if i not in pal:
            pal[i] = 'lightgray'
    plot_auc_mtx(plot,
                 hue='organ',
                 pal=None,
                 reg=reg,
                 figsize=(6, 6),
                 fig='test',
                 d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15', 'CS14-15_E3S2': 'CS14-15',
                        'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                        'CS23_E1S1':'CS23'}) #non-skippable step, to add stage2 col in plot df

    for i in ['CS20', 'CS23']:
        plot_auc_mtx(plot.loc[plot.stage2==i,:],  #---122123
                     hue='organ',
                     reg=reg,
                     pal=pal,
                     figsize=(6, 6),
                     fig=str(reg)+str(i)+'_brain_all_organ_12212023',
                     d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                        'CS14-15_E3S2': 'CS14-15',
                        'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                        'CS23_E1S1': 'CS23'}
                     )

#% plot whole embryo as control
regs = ['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
for reg in regs:
    stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
    pal = {'Whole Embryo': 'lightgray', 'Brain': 'skyblue'}
    plot = stack_duplicate_organ(plot, 'Brain')
    plot_auc_mtx(plot,
                 reg=reg,
                 hue='binary_organ',
                 fig=reg+'boxplot_Brain_embryo_ctrl_12212023',
                 figsize=(6, 6),
                 pal=pal,
                 d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                    'CS14-15_E3S2': 'CS14-15',
                    'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                    'CS23_E1S1': 'CS23'}
                         )


#% plot p value
from scipy import stats
stagei = []
organi = []
regi = []
pi = []
regs = ['DLX1(+)', 'DLX2(+)', 'THRA(+)', 'DMRTA2(+)']
pcw2organ = {'CS20':'Brain',
             'CS23':'Brain'}
for reg in regs:
    stages=['CS20_E1S7', 'CS20_E1S6', 'CS23_E2S1', 'CS23_E1S1']
    plot = concat_auc_mtx_list(read_auc_mtx_list(reg=reg, stages=stages), stages=stages)
    pal = {'Whole Embryo': 'lightgray', 'Brain': 'skyblue'}
    plot = stack_duplicate_organ(plot, 'Brain')
    plot_auc_mtx(plot,
                 reg=reg,
                 hue='binary_organ',
                 fig=reg+'boxplot_Brain_embryo_ctrl_12212023',
                 figsize=(6, 6),
                 pal=pal,
                 d={'CS12-13_E2S3': 'CS12-13', 'CS12-13_E2S4': 'CS12-13', 'CS14-15_E1S3': 'CS14-15', 'CS14-15_E1S4': 'CS14-15', 'CS14-15_E3S1': 'CS14-15',
                    'CS14-15_E3S2': 'CS14-15',
                    'CS17_E1S10': 'CS17', 'CS17_E1S8': 'CS17', 'CS20_E1S7': 'CS20', 'CS20_E1S6': 'CS20', 'CS23_E2S1': 'CS23', 'CS23_E2S10': 'CS23',
                    'CS23_E1S1': 'CS23'}
                         )
    for i in ['CS20', 'CS23']:
        dat = plot.loc[plot.stage2==i,:]
        dat1 = dat.loc[dat.binary_organ=='Whole Embryo', :]
        dat2 = dat.loc[dat.binary_organ==pcw2organ[i], :]
        pi.append(stats.mannwhitneyu(dat1[reg], dat2[reg]).pvalue)
        organi.append(pcw2organ[i])
        stagei.append(i)
        regi.append(reg)

pd.DataFrame({'stage':stagei, 'organ':organi, 'regulon':regi, 'pvalue':pi})