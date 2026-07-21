library(igraph)
library(dplyr)

# data_dir <- "C:/Users/HP/Documents/Github/data_dir"
data_dir <- "/home/user-kp/Documents/GitHub/data_dir"

organism_code_key = c('human'='9606', 'yeast'='559292', 'fly'='7227', 'worm'='6239', 'pombe'='284812', 'mouse'='10090')
gi <- c('Synthetic Lethality', 'Negative Genetic')

gi_tag <- 'sl'
tag <- 'bg_3_5_172'

# Preprocessing

source('./preprocessing/process_pombe_id_map.R')
print('Pombe map complete')
source('./preprocessing/process_sl_files.R')
print('SL files complete')
source('./preprocessing/all_sl_genes_list.R')
print('SL gene lists complete')
source('./preprocessing/make_gene_list.R')
print('Final gene list complete')
source('./preprocessing/go_term_features.R')
print('Go term processing complete')

# Processing features


source('./feature_processing/process_features.R')
print('Completed feature processing')

source('')

source('./analysis/analysis_new.R')
print('Completed analysis')

