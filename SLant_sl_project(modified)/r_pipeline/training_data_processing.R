library(ggplot2)
library(igraph)
library(caret)
library(mlbench)
library(plotROC)
library(pROC)
library(dplyr)

library(doMC)
registerDoMC(cores = 8)


data_dir <- '/its/home/gb293/phd/data/slorth'
gi_tag <- 'sl'
tag <- 'all'

process_training_data <- function(features) {
  

  print('preprocess features')
  
  #print(str(features))
  features <- features %>%
    mutate(cross=as.integer(cross), share_community=as.integer(share_community)) 
  features <- features %>% select(-go_terms_f1, -go_terms_c1, -go_terms_p1, -go_terms_f2, -go_terms_c2, -go_terms_p2, -shared_go_c, -shared_go_f, -shared_go_p, -community1, -community2, -share_community)
  #print(str(features))  
  #print(dim(features))
  

  # unlabelled<- unlabelled[sample(nrow(unlabelled)),]
  
  ### 1 ### remove testpairs with genes from training pairs
  training <- features

  training_gene_list <- c(training$gene1, training$gene2)
  training_gene_list <- as.data.frame(table(training_gene_list)) %>%
    select(gene=training_gene_list, count=Freq) %>%
    arrange(count) %>%
    select(gene) %>%
    unlist() %>%
    as.vector()

  print(length(training_gene_list))
  train_filter = training_gene_list[c(TRUE, FALSE)]

  print('#o#o#o#o#o#o')
  print(length(training_gene_list))
  print(head(train_filter))
  print(length(train_filter))

  testing_temp <- training %>%
         filter(gene1 %in% train_filter & gene2 %in% train_filter )
  training_temp <- training %>%
         filter(!gene1 %in% train_filter & !gene2 %in% train_filter )

  print(nrow(testing_temp))
  print(nrow(training_temp))

  test_sl <- filter(testing_temp, sl==1)
  test_non_sl <- filter(testing_temp, sl==0)

  training_sl <- filter(training_temp, sl==1)
  training_non_sl <- filter(training_temp, sl==0)

  testing <- rbind(test_sl, test_non_sl[sample(nrow(test_sl)),]) %>% mutate(t_set='test') 
  training <- rbind(training_sl, training_non_sl[sample(nrow(training_sl)),]) %>% mutate(t_set='train')

  print('--------------------')
  print(table(testing$sl))
  print(table(training$sl))
  print('-------------------')


  print('Sew them back together for normalisation')
  training_data <- rbind(testing, training)

  #print(head(training))

  print('Normalise feature data')
  genes <- training_data %>% select(gene1, gene2)
  labels <- training_data %>% select(t_set, sl)
  features <- training_data %>%
    select(-gene1, -gene2, -t_set, -sl)
  preprocessParams <- preProcess(features, method=c("center"))
  features <- predict(preprocessParams, features)
  training_data <- cbind(genes, features, labels)

  training_data <- training_data[sample(nrow(training_data)),] ### and randomise

  training <- training_data %>% filter(t_set=='train') %>% select(-t_set)
  testing <- training_data %>% filter(t_set=='test') %>% select(-t_set)



  print('######################################')
  print(nrow(testing))
  print(nrow(training))
  print('######################################')

  
  ##############
  
  ### 2 ##### Normal holdout code

  # print('Undersample')
  # ratio <- 1 ###############  To change ratio between sl and non-sl
  # non_sl <- filter(features, sl==0)
  # print('make non_sl_pairs')
  # non_sl_pairs <- sample_n(non_sl, nrow(filter(features, sl==1))*ratio)
  # #print('Make unlabelled')
  # #unlabelled <- anti_join(non_sl, non_sl_pairs)
  # print('Make sl_pairs')
  # sl_pairs <- filter(features, sl==1)
  # print('Make training')
  # training <- rbind(non_sl_pairs, sl_pairs)
  # 
  # print('Normalise feature data')
  # genes <- training %>% select(gene1, gene2)
  # labels <- training %>% select(sl)
  # features <- training %>%
  #   select(-gene1, -gene2, -sl)
  # preprocessParams <- preProcess(features, method=c("center"))
  # training <- predict(preprocessParams, features)
  # 
  # training <- cbind(genes, features, labels)
  # 
  # print('Make test holdout')
  # trainIndex <- createDataPartition(training$sl, p = .7,
  #                                   list = FALSE,
  #                                   times = 1)
  # testing  <- training[-trainIndex,]
  # training <- training[ trainIndex,]
  
  #################
  

  training$sl <- factor(make.names(training$sl))
  testing$sl <- factor(make.names(testing$sl))
  #unlabelled$sl <- factor(make.names(unlabelled$sl))
  
  print('######################################')
  print(table(testing$sl))
  print(table(training$sl))
  print('######################################')
  
  return(list('training'=training, 'testing'=testing)) 
}


print('Analysis!')
# 
# organisms <- c('human', 'yeast', 'fly', 'worm',  'pombe')
# 
# 
# for ( organism_name in organisms ) {
#   
# 
#   print(sprintf('loading %s', organism_name))
#   training_features <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
#   print('loaded!')
#   print(dim(filter(training_features, sl==1)))
#   
#   training_data <- process_training_data(training_features)
#   training <- training_data[['training']]
#   testing <- training_data[['testing']]
#   nrow(training)
#   nrow(testing)
#   print(training$gene1 %in% testing$gene1)
#   print(training$gene2 %in% testing$gene1)
#   print(training$gene2 %in% testing$gene2)
#   
#   rm(training_features)
#   rm(training_data)
#   
#   write.table(training, sprintf('%s/training/%s_training_%s_%s.csv', data_dir, organism_name, gi_tag, tag), row.names = F, sep='\t', quote = F)
#   write.table(testing, sprintf('%s/training/%s_testing_%s_%s.csv', data_dir, organism_name, gi_tag, tag), row.names = F, sep='\t', quote = F)
#   
#   
#   
#   print(sprintf('%s balance', organism_name))
#   print(nrow(training))
#   print(table(training$sl))
#   print(sprintf('%s balance', organism_name))
#   print(nrow(testing))
#   print(table(testing$sl))
# 
# }


##########  legacy testing
organisms <- c('yeast',  'pombe')


for ( organism_name in organisms ) {
  
  
  print(sprintf('loading %s', organism_name))
  training_features <- read.table(sprintf('%s/training/%s_full_features_%s.csv', data_dir, organism_name, gi_tag), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
  
  print('loaded!')
  print(dim(filter(training_features, sl==1)))
  training_data <- process_training_data(training_features)
  training <- training_data[['training']]
  testing <- rbind( training_data[['testing']] )
  
  
  tr_pos <- training %>%
    filter(sl=='X1')
  tr_neg <- training %>%
    filter(sl=='X0')
  
  legacy_pairs <- read.table(sprintf("%s/sl_files/processed/%s_%s_old.csv", data_dir, organism_name, gi_tag), sep=',', header=TRUE, fill=T, stringsAsFactors = F)
  
  tr_pos <- tr_pos %>%
    filter(gene1 %in% legacy_pairs$gene1 & gene2 %in% legacy_pairs$gene2)
  
  training = rbind(tr_pos, tr_neg)
  

  te_pos <- testing %>%
    filter(sl=='X1')
  te_neg <- testing %>%
    filter(sl=='X0')
  
  print(str(te_pos))
  print(str(te_neg))
  
  te_pos <- te_pos %>%
    filter(gene1 %in% legacy_pairs$gene1 & gene2 %in% legacy_pairs$gene2)
  
  testing = rbind(te_pos, te_neg)
  
  
  write.table(training, sprintf('%s/training/%s_training_%s_%s_old.csv', data_dir, organism_name, gi_tag, tag), row.names = F, sep='\t', quote = F)
  write.table(testing, sprintf('%s/training/%s_testing_%s_%s_old.csv', data_dir, organism_name, gi_tag, tag), row.names = F, sep='\t', quote = F)
  
  
 

}

