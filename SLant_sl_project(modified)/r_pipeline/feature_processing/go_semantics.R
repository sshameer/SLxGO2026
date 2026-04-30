
#sudo apt-get install curl
#install sudo apt-get install libcurl4-openssl-dev libssl-dev 

library(org.Hs.eg.db)
library(AnnotationHub)
library(GOSemSim)
library(dplyr)
library(reshape)
library(ggplot2)

data_dir <- '/its/home/gb293/phd/data/slorth'
gi_tag <- 'ssl'
organism_name <- 'human'
gene_pairs <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
genes <- gene_pairs %>%
  select(gene1) %>%
  distinct() %>%
  unlist() %>%
  as.vector()


hub <- AnnotationHub()
q <- query(hub, "Cricetulus")
id <- q$ah_id[length(q)]
Cgriseus <- hub[[id]]

hsGO <- godata('org.Hs.eg.db', keytype = "ENSEMBL", ont="MF")

head(genes)
sem=mgeneSim(genes, semData=hsGO, measure="Jiang")


sem_melt <- melt(sem) %>%
  select(gene1=X1, gene2=X2, sem_score=value) %>%
  mutate(gene1=as.character(gene1), gene2=as.character(gene2)) %>%
  filter(gene1!=gene2)

sem_sort <- sem_melt %>%
  rowwise() %>% 
  mutate(min_gene=min(gene1, gene2),  max_gene=max(gene1, gene2)) %>%
  as.data.frame()

sem_data <- sem_sort %>%
  select(gene1 = min_gene, gene2 = max_gene, sem_score) %>%
  distinct()

head(sem_data)

gene_labels <- gene_pairs %>%
  select(gene1, gene2, sl)

sem_data <- sem_data %>%
  left_join(gene_labels)

write.table(sem_data, 'go_sem_data.csv')


is_sl <- filter(sem_data, sl==1) 
non_sl <- filter(sem_data, sl==0) 
non_sl <- sample_n(non_sl, nrow(is_sl))
print('make non_sl_pairs')

t.test(is_sl$sem_score, non_sl$sem_score)

sem_data_balanced <- rbind(is_sl, non_sl)

sl_r <- filter(sem_data_balanced, sl==1)
non_sl_r <- filter(sem_data_balanced, sl==0)





ggplot() +
  geom_histogram(data=non_sl_r, aes(x=sem_score, fill=sl), binwidth=.01, alpha=.5, position="identity", fill='cornflowerblue') +
  geom_histogram(data=sl_r, aes(x=sem_score, fill=sl), binwidth=.01, alpha=.6, position="identity", fill='pink') 
  




ggplot(sem_data_balanced) +



