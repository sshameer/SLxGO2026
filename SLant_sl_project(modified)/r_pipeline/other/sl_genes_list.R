

library(dplyr)

data_dir = '/its/home/gb293/phd/data/slorth'

human_file = sprintf("%s/sl_files/processed/human_%s.csv", data_dir, 'sl')
bg_file <- sprintf('%s',  human_file)
bg_pairs <- read.table(bg_file, fill=T, header=T, sep=",", quote='/"', comment.char = '', stringsAsFactors = FALSE)

head(bg_pairs)


ranked_list <- data.frame('gene'=c(bg_pairs$gene1, bg_pairs$gene2))

ranked_list <- data.frame(table(ranked_list)) %>%
  arrange(desc(Freq)) %>%
  select(ranked_list)

head(ranked_list)

write.table(h_sl, 'human_sl_list_ranked.csv', quote = F, row.names = F)

str(h_sl)
gene_list <- read.csv(sprintf("~/Desktop/full_gene_list.txt", data_dir)) %>%
  select(gene = Gene.stable.ID) %>%
  distinct() %>%
  unlist() %>%
  as.vector()

str(gene_list)

h_sl

non_sl <- setdiff(gene_list, h_sl)
non_sl <- sample(non_sl, 1000)

write.table(non_sl, sprintf("human_non_sl_list.csv", data_dir), quote = F, row.names = F)

