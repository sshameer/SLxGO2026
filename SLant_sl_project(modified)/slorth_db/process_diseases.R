
library(dplyr)
data_dir <- '/home/g/gb/gb293/phd/data/slorth'

diseases <- read.table(sprintf('%s/webapp_data/census.tsv', data_dir), header=TRUE, sep='\t', stringsAsFactors = F, fill=T, comment.char = '', quote = c('\"'))
diseases <- diseases %>%
  select(gene=Gene.Symbol, dis_som=Tumour.Types.Somatic., dis_sl = Tumour.Types.Germline.)

som <- diseases %>%
  select(gene, dis = dis_som)
sl <- diseases %>%
  select(gene, dis = dis_sl)

diseases_all <- rbind(som, sl)

diseases_all <- diseases_all %>%
  mutate(dis = gsub('\\(.*?\\)', '', dis)) %>%
  mutate(dis_l = strsplit(dis, split=',')) %>%
  select(gene, dis_l)

diseases_un <- diseases_all %>%
  tidyr::unnest() %>%
  mutate(dis_l = trimws(dis_l)) %>%
  distinct()

diseases_un %>%
  filter(gene=='BRCA2')


write.table(diseases_un, sprintf('%s/webapp_data/diseases.csv', data_dir), sep='\t', quote = F, row.names=F, col.names = F)
diseases_un

