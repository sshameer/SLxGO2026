library(dplyr)


organism_code_key = c('human'='9606', 'yeast'='559292', 'fly'='7227', 'worm'='6239', 'pombe'='284812', 'mouse'='10090')


sl <- read.csv('~/phd/data/slorth/sl_files/biogrid/BIOGRID-ALL-3.5.172.tab2.txt', sep='\t')

table(sl$Experimental.System)






interaction_type = c('Synthetic Lethality', 'Negative Genetic', 'Synthetic Growth Defect', 'Dosage Growth Defect', 'Dosage Lethality')
                     
sl_filter <- sl %>%
  filter(Organism.Interactor.A %in% as.vector(organism_code_key)) %>%
  filter(Experimental.System %in% interaction_type)

head(sl_filter)

sl_filter %>%
  select(Pubmed.ID) %>%
  distinct()


print(table(sl_filter$Organism.Interactor.A))
sum(table(sl_filter$Organism.Interactor.A))


