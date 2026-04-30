


process_biogrid_data <- function(organism, theshold) {
  print(organism)
  bg <- read.table(sprintf('%s/sl_files/biogrid/BIOGRID-ALL-3.4.156.tab2.txt', data_dir), fill=T, header=T, sep="\t", quote="", comment.char = '', stringsAsFactors = FALSE)
  table(bg$Organism.Interactor.A)
  
  pairs <- bg %>%
    filter(Experimental.System %in% gi & Organism.Interactor.A==organism_code_key[tolower(organism)]) %>%
    select(genea=Official.Symbol.Interactor.A, geneb=Official.Symbol.Interactor.B, ref=X.BioGRID.Interaction.ID) %>%
    rowwise() %>%
    mutate(gene1=min(genea, geneb), gene2=max(genea,geneb)) %>%
    select(gene1, gene2, ref)
  str(pairs)
  
  pairs <- pairs %>%
    group_by(gene1, gene2) %>%
    mutate(refs = paste0(ref, collapse = ", ")) %>%
    as.data.frame()
  
  head(pairs)
  
  pairs <- pairs %>%
    group_by(gene1, gene2, refs) %>%
    summarise(count=n()) %>%
    as.data.frame()
  
  head(pairs)
  max_count <- max(pairs$count)
  max_count
  
  pairs <- pairs %>%
    mutate(score = 1+(log(count)/log(max_count))) %>%
    mutate(score2 = count) %>%
    arrange(desc(count))
  head(pairs, 20)
  
  sym_map <- read.table(sprintf('%s/id_maps/%s_id_map.txt', data_dir, tolower(organism)), header=TRUE, sep='\t', fill=T, comment.char = '', quote = '', stringsAsFactors = F) %>%
    select(Gene.ID, Associated.Gene.Name) %>%
    distinct(Associated.Gene.Name, .keep_all=T) ## This is kind of hacky!  remoing dupicated ensg for syms
  
  pairs_id <- pairs %>%
    rowwise() %>%
    left_join(sym_map, c('gene1' = 'Associated.Gene.Name')) %>%
    left_join(sym_map, c('gene2' = 'Associated.Gene.Name')) %>%
    distinct()
  
  pairs_formatted <- pairs_id %>%
    mutate(organism=orgs[organism], source='BioGRID', type=toupper(gi_tag)) %>%
    select(gene1, gene2, id1=Gene.ID.x, id2=Gene.ID.y, type, organism, source, refs, score=count) %>%
    na.omit() %>%
    as.data.frame()
  
  write.table(pairs_formatted, sprintf('%s/webapp_data/%s_biogrid_pairs_%s.csv', data_dir, tolower(organism), gi_tag), sep='\t', quote=F, row.names=F)

  return(pairs_formatted)

}

h = process_biogrid_data('Human', 1)
head(h)

if(gi_tag == 'sl') {
  process_biogrid_data('Yeast', 3)
  process_biogrid_data('Fly', 1)
  process_biogrid_data('Worm', 1)
  process_biogrid_data('Pombe', 2)
} else {
  process_biogrid_data('Yeast', 1)
}


