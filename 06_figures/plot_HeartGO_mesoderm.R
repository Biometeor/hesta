setwd("D:/work/project/hg_embryo/notebooks/revision_DEG_GO_4zhaiman")
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(Polychrome)
library(RColorBrewer)

df = read.csv('csv/Heart_mesoderm.csv',sep = ',', check.names = FALSE) #preped in Python

#--- Count matrix
mat = df[,c('Stage', 'GO', 'Count')]
mat = reshape(mat, idvar = "Stage", timevar = "GO", direction = "wide",)
mat[is.na(mat)] <- 0
rownames(mat) = mat[,'Stage']
row_names = rownames((mat))
mat$Stage= NULL
col_names = colnames(mat)
col_names = gsub("^.{0,6}", "", col_names)
colnames(mat) = col_names
# #---order rows by descending col sum
# go_names = names(sort(colSums(mat), decreasing = T))
#--reorder mat
# mat = mat[,go_names]
id_names = rownames(mat)
#--to matrix formata
mat = apply(as.matrix.noquote(mat),2,as.numeric)

#--- pd.adjust matrix
pmat = df[,c('Stage', 'GO', 'p.adjust')]
pmat = reshape(pmat, idvar = "Stage", timevar = "GO", direction = "wide",)
pmat[is.na(pmat)] <- 0
rownames(pmat) = pmat[,'Stage']
pmat$Stage = NULL
pcol_names = colnames(pmat)
pcol_names = gsub("^.{0,9}", "", pcol_names)
colnames(pmat) = pcol_names
#--reorder mat by colsum of Count mat
# pmat = pmat[,go_names]
#--to matrix format
pmat = apply(as.matrix.noquote(pmat),2,as.numeric) 

#-------drop dotplot with 00000000
df_anno = df[,c( 'Tissue', 'Stage')] #'Index',
df_anno = df_anno[!duplicated(df_anno), ]
# df_anno = df_anno[rownames(df_anno)!='148',]
# df_anno = df_anno[rownames(df_anno)!='78',]
#---For mannually sort tissue order
# write.table(df_anno,file="csv/new_ectoderm_RowAnnotation_ql.csv", quote=F,sep=",")
#-------mannually reorder tissue in RowAnnotation file, and then read in 
# df_anno = read.csv('csv/new_ectoderm_RowAnnotation_ql.csv', check.names = FALSE)
# df_anno = df_anno[rownames(df_anno)!='12',]


col_fun = circlize::colorRamp2(c(0, 0.02), c('#ee7a6e','lightgreen'))
stage_order = c("CS23","CS20","CS19","CS18","CS17","CS14-15","CS12-13")
col1 = c('Skeletal_Muscle'='#a7cb70', 'Bone'='#f4f4b4', 'Kidney'='#b6b6d2', 'Heart'='#ef9e9f')
col2 <- setNames(RColorBrewer::brewer.pal(7, "Blues"), rev(stage_order))  #unique(df_anno$Stage)
col.list <- list(Tissue = col1, Stage = col2)
row_ha<- HeatmapAnnotation(
  df = df_anno,
  col=col.list,
  show_annotation_name  = FALSE,
  which = 'row',
  annotation_legend_param =list(labels_gp = gpar(fontsize = 6),
                                title_gp = gpar(fontsize = 6, fontface = "bold"),
                                grid_width = unit(2, "mm"))
)


layer_fun = function(j, i, x, y, w, h, fill){
  grid.rect(x = x, y = y, width = w, height = h, 
            gp = gpar(col = NA, fill = NA))
  grid.circle(x=x,y=y,r= (log(pindex(mat, i, j)/100)+5)/3 * unit(1, "mm"),
              gp = gpar(fill = col_fun(pindex(pmat, i, j)), col = NA))}


lgd_list = list(
  Legend( labels = c(10,20,30,40,50), 
          title = "Count", 
          labels_gp = gpar(fontsize = 6), 
          title_gp = gpar(fontsize = 6, fontface = "bold"),grid_width = unit(2, "mm"),
          graphics = list(
            function(x, y, w, h) grid.circle(x = x, y = y, r = (log(0.1)+5 )/3* unit(1, "mm"),
                                             gp = gpar(fill = "black")),
            function(x, y, w, h) grid.circle(x = x, y = y, r = (log(0.2)+5 )/3 * unit(1, "mm"),
                                             gp = gpar(fill = "black")),
            function(x, y, w, h) grid.circle(x = x, y = y, r = (log(0.3)+5 )/3 * unit(1, "mm"),
                                             gp = gpar(fill = "black")),
            function(x, y, w, h) grid.circle(x = x, y = y, r = (log(0.4)+5 )/3 * unit(1, "mm"),
                                             gp = gpar(fill = "black")),
            function(x, y, w, h) grid.circle(x = x, y = y, r = (log(0.5)+5 )/3 * unit(1, "mm"),
                                             gp = gpar(fill = "black"))
          )))


col_names = c(
  "CNCC development involved in outflow tract morphogenesis",
  "cardiac conduction system development"                   ,
  "CNCC differentiation involved in heart development"   ,
  
  "outflow tract morphogenesis"                             ,
  "cardiac septum development"                              ,
  "ventricular septum morphogenesis"                        ,
  "atrial septum morphogenesis"                             ,
  "endocardial cushion development"                         ,
  "hydrogen peroxide catabolic process"                     ,
  
  
  "heart trabecula morphogenesis"                           ,
  
  "aortic valve development"                                ,
  "regulation of heart rate"                                ,
  "cardiac conduction"                                      
  
  
  
)

rownames(mat) = df_anno$Stage
rownames(pmat) = df_anno$Stage

pdf('figures/Heart_mesoderm2.pdf', width = 3.5, height = 4)
hp<- Heatmap(mat,
             heatmap_legend_param=list(title="p.adjust", 
                                       labels_gp = gpar(fontsize = 6), 
                                       title_gp = gpar(fontsize = 6, fontface = "bold"),
                                       grid_width = unit(2, "mm"),
                                       legend_height= unit(2, "mm")),
             # column_title = "clustered dotplot", 
             col=col_fun,
             rect_gp = gpar(type = "none"),
             layer_fun = layer_fun,
             # row_km = 4,
             border = "gray",
             cluster_rows =F,
             cluster_columns = F,
             width = 16,
             height = 10,
             column_names_side = "top",
             column_names_rot = 90,
             column_names_max_height = unit(10, "cm"),
             column_names_gp = gpar(fontsize = 8),
             row_gap = unit(.5,"mm"),
             # split = splits,
             left_annotation  = row_ha,
             row_title=NULL,
             column_order  = col_names,
             show_row_names =FALSE
)

draw( hp, annotation_legend_list = lgd_list) #heatmap_legend_side="top", annotation_legend_side="top",legend_grouping = "original
dev.off()