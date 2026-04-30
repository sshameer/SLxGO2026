#library(dplyr)

#data_dir <- '/home/g/gb/gb293/phd/data/slorth'

id_map <- read.table(sprintf('%s/id_maps/pombe_id_map_raw.txt', data_dir), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '')

id_map <- id_map %>%
  mutate(Protein.stable.ID = gsub('.1:pep', "", Protein.stable.ID))
  
write.table(id_map, sprintf('%s/id_maps/pombe_id_map.txt', data_dir), row.names = F, quote = F, sep='\t')
