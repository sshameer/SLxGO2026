drug_data <- read.csv(sprintf('%s/drug_data/Drug_Prots.csv',data_dir), stringsAsFactors = F, header = T)
head(drug_data)
uniprot_key <- read.csv(sprintf('%s/drug_data/hugo_uniprot.csv', data_dir), stringsAsFactors = F, col.names=c('hugo', 'uniprot'))
head(uniprot_key)
drug_data <- drug_data %>%
  left_join(uniprot_key, by=c('ACCESSION' = 'uniprot')) %>%
  select(drug_name=PARENT_PREF_NAME, description=MECHANISM_OF_ACTION, gene_name=hugo, protein_id=ACCESSION) %>%
  na.omit()
head(drug_data)


write.table(drug_data, sprintf('webapp_data/drug_data.csv'), sep='\t', quote=F, row.names=F, col.names = F)
