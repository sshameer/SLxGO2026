library(tools)
library(ggplot2)
library(ggthemes)
library(caret)
library(mlbench)
library(dplyr)
library(reshape2)
library(igraph)
library(stringr)


library(cowplot)

data_dir = '/its/home/gb293/phd/data/slorth'


read_full_feature_data <- function(organism) {
  features <- read.table(sprintf('%s/training/%s_training_sl_90.csv', data_dir,organism), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)
  features <- features %>%
    mutate(sl=replace(sl, sl=='X1', 'SSL')) %>%
    mutate(sl=replace(sl, sl=='X0', 'non-SSL'))
  return(features)
}

read_features_data <- function(file_name) {
  features <- read.table(sprintf('%s/training/%s', data_dir, file_name), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)  # sl <- features$sl
  features <- features %>%
    mutate(sl=replace(sl, sl=='X1', 'SSL')) %>%
    mutate(sl=replace(sl, sl=='X0', 'non-SSL'))
  return(features)
}

plot_distributions <- function(features, organism) {
  features <- select(features, -cross, -share_community, -adjacent)
  preprocessParams <- preProcess(features, method=c("range"))
  features <- predict(preprocessParams, features)
  melt <- melt(features, id='sl', variable.name = 'feature')
  distribution <- ggplot(melt) +
    aes(y=value, x=sl, fill=sl) +
    geom_violin() +
    facet_wrap(~feature, ncol=6) +
    ggtitle(toTitleCase(sprintf('%s features distribution', organism))) +
    theme_bw() +
    theme(text = element_text(size=8))
  
  ggsave(sprintf('%s/results/recent/%s_distribution_may.pdf', data_dir, organism), distribution)
}

plot_col_dist <- function(features, organism, col_name) {
  ggplot(features) +
    aes_string(x=col_name, y='..density..',fill='sl', group='sl') +
    geom_density(adjust=7, alpha=0.5) +
    ggtitle(sprintf('%s', toTitleCase(organism)))
}

plot_cols_grid <- function(col_name) {
human_path <- plot_col_dist(human_features, 'human', col_name)
yeast_path <- plot_col_dist(yeast_features, 'yeast', col_name)
worm_path <- plot_col_dist(worm_features, 'worm', col_name)
fly_path <- plot_col_dist(fly_features, 'fly', col_name)
pombe_path <- plot_col_dist(pombe_features, 'pombe', col_name)
path_grid <- plot_grid(human_path, yeast_path, worm_path, fly_path, pombe_path, ncol = 2)
ggsave(sprintf('results/recent/%s_distribution.pdf', col_name), path_grid)
return(path_grid)
}

human_features <- read_features_data('human_training_sl_90.csv')
yeast_features <- read_full_feature_data('yeast')
worm_features <- read_full_feature_data('worm')
fly_features <- read_full_feature_data('fly')
pombe_features <- read_full_feature_data('pombe')

### t.test for individual features
nsl <- human_features %>%
  filter(sl=='non-SSL') %>%
  select(mutual_neighbours)
sl <- human_features %>%
  filter(sl=='SSL') %>%
  select(mutual_neighbours)
t.test(nsl, sl)

### Violin plots of distributions 
plot_distributions(human_features, 'human')
plot_distributions(yeast_features, 'yeast')
plot_distributions(worm_features, 'worm')
plot_distributions(fly_features, 'fly')
plot_distributions(pombe_features, 'pombe')


### Density distributions of single features
spa <- plot_cols_grid('shortest_path')
adh <- plot_cols_grid('cohesion')
sgo <- plot_cols_grid('shared_go_count_f')
adj <- plot_cols_grid('mutual_neighbours')


##################
#### Process go-features for anaysis
##################

human_features_full <- read_features_data('human')

go_count <- human_features_full %>%
  select(go_terms_f1, go_terms_f2, go_terms_p1, go_terms_p2, go_terms_c1, go_terms_c2, sl) %>%
  rowwise() %>%
  mutate(go_f1_count=length(unlist((strsplit(go_terms_f1, split=', ')))), go_f2_count=length(unlist((strsplit(go_terms_f2, split=', '))))) %>%
  mutate(go_p1_count=length(unlist((strsplit(go_terms_p1, split=', ')))), go_p2_count=length(unlist((strsplit(go_terms_p2, split=', '))))) %>%
  mutate(go_c1_count=length(unlist((strsplit(go_terms_c1, split=', ')))), go_c2_count=length(unlist((strsplit(go_terms_c2, split=', ')))))
  summary(go_count$sl)
# 
# ggplot(go_count) +
#   aes(x=go2_count, fill=factor(sl), group=factor(sl)) +
#   geom_density(adjust=7, alpha=0.3) 
  
get_go_pairs <- function(go_col1, go_col2) {
  go1 <- unlist(strsplit(go_col1, ', '))
  go2 <- unlist(strsplit(go_col2, ', '))
  row_pairs <- c()
  for(i in 1:length(go1)) {
    for(j in 1:length(go2)) {
      genea=min(go1[i], go2[j]) 
      geneb=max(go1[i], go2[j])
      row_pairs <- c(row_pairs, paste(genea, geneb, collapse='-'))
    }
  }
  #go_pairs <- data.frame(path_a=patha, path_b=pathb)
  return(row_pairs)
}

human_go <- human_features_full %>%
  filter(sl==1) %>%
  #sample_n(5000) %>%
  select(go_terms_f1, go_terms_f2, go_terms_p1, go_terms_p2, go_terms_c1, go_terms_c2)

go_pairs_f = c()
go_pairs_p = c()
go_pairs_c = c()
for(i in 1:nrow(human_go)){
  go_pairs_f <- c(go_pairs_f, get_go_pairs(human_go$go_terms_f1[i], human_go$go_terms_f2[i]))
  go_pairs_p <- c(go_pairs_p, get_go_pairs(human_go$go_terms_p1[i], human_go$go_terms_p2[i]))
  go_pairs_c <- c(go_pairs_c, get_go_pairs(human_go$go_terms_c1[i], human_go$go_terms_c2[i]))
}


process_go_df <- function(go_df) {
  go1 <- sapply(go_df$go_pairs, function(x) as.vector(unlist(strsplit(as.character(x), split = ' '))[1]))
  go2 <- sapply(go_df$go_pairs, function(x) as.vector(unlist(strsplit(as.character(x), split = ' '))[2]))
  go_df$go1 <- go1
  go_df$go2 <- go2
  go_names <- read.csv(sprintf('%s/go_terms/go_term_names.csv', data_dir), sep=',', stringsAsFactors = F)
  go_df <- go_df %>%
    left_join(go_names, by=c('go1'= 'id')) %>%
    left_join(go_names, by=c('go2'= 'id'))
  print(head(go_df))
  go_df <- go_df %>%  
    mutate(name1=name.x, name2=name.y) %>%
    select(-name.x, -name.y)
  go_df <- go_df %>%
    na.omit() %>%
    mutate(go_names=sprintf('%s - %s', name1, name2))
  return(go_df)
}

go_df_f <- process_go_df(data.frame(go_pairs_f))
go_df_p <- process_go_df(data.frame(go_pairs_p))
go_df_c <- process_go_df(data.frame(go_pairs_c))

go_df_f_self <- go_df_f %>%
  mutate(self=(go1==go2))
go_df_p_self <- go_df_p %>%
  mutate(self=(go1==go2))
go_df_c_self <- go_df_c %>%
  mutate(self=(go1==go2))


summary(go_df_f_self)
summary(go_df_p_self)
summary(go_df_c_self)

go_list <- c(as.vector(go_df_p$name1), as.vector(go_df_p$name2))
length(go_list)
go_all <- data.frame(go=go_list)
go_count <- data.frame(table(go_all))
go_count %>%
  arrange(desc(Freq)) %>%
  head(50)


###
# find NAs in go_names for replacement]
unique_missing_go_terms <- function(go_df) {
missing1 <- filter(go_df, str_detect(go_names, 'NA -'))
missing2 <-filter(go_df, str_detect(go_names, '- NA'))
return(unlist(c(missing1, missing2)))
}

unique_missing_go_terms(go_df_f)
unique_missing_go_terms(go_df_c)
unique_missing_go_terms(go_df_p)



make_go_graph <- function(go_df, go_label) {
  nodes <- unique(as.vector(as.matrix(go_df[,c("name1", "name2")])))
  go_graph <- graph_from_data_frame(d=go_df[,c("name1", "name2")], vertices=nodes, directed=F)
  write_graph(go_graph, sprintf('results/recent/go_terms_%s.gml', go_label), format = c("gml"))
}

make_go_graph(go_df_f, 'f')
make_go_graph(go_df_p, 'p')
make_go_graph(go_df_c, 'c')


chart_go_terms <- function(go_df, go_label) {
  go_summary <- go_df %>%
    group_by(go_names) %>%
    dplyr::summarise(n=n()) %>%
    arrange(desc(n))
  top_share_go <- head(go_summary,20)
  print(top_share_go)
  go_share_gg <- ggplot(top_share_go) +
    aes(x=as.character(go_names), y=n) +
    geom_col(fill='cornflowerblue') +
    labs(x='GO term name', y='count') +
    theme(text = element_text(size=10),
          axis.text.x = element_text(angle=90, hjust=1, size=8))
  go_share_gg
  ggsave(sprintf('results/recent/top_go_%s_share.pdf', go_label), go_share_gg)
}

chart_go_terms(go_df_f, 'f')
chart_go_terms(go_df_p, 'p')
chart_go_terms(go_df_c, 'c')



go_fisher_test <- function(self_sl, self_non_sl, non_self_sl, non_self_non_sl) {
  input =(sprintf("
  Variation   SSL  Non-SSL
   'not-self'      %s          %s
   'self'  %s          %s
  ", self_sl, self_non_sl, non_self_sl, non_self_non_sl))
  M = as.matrix(read.table(textConnection(input),
                                header=TRUE,
                                row.names=1))
  fisher.test(M, alternative="two.sided")
}

go_fisher_test(20115, 23410, 491, 769)
go_fisher_test(245682, 139007, 344, 166)
go_fisher_test(22473, 33097, 690, 792)

count_sl_genes <- function(df){
  sl_genes_df <- human_features_full %>%
    filter(sl==1)
  
  h_genes <- unique(unlist(c(sl_genes_df$gene1,sl_genes_df$gene2)))
  length(h_genes)
  sprintf('%s genes in %s pairs',  length(h_genes), nrow(sl_genes_df))
}

count_sl_genes(human_features_full)

# ggplot(human_features) +
#   aes(x=shortest_path, fill=factor(sl)) +
#   geom_density(adjust=4) +
#   ggtitle(sprintf('Huamn features distribution'))

# non_sl_pairs <- sample_n(filter(features, sl==0), nrow(filter(features, sl==1)))
# sl_pairs <- filter(features, sl==1) 
# features <- rbind(non_sl_pairs, sl_pairs)
# 
# nrow(sl_pairs)
# nrow(non_sl_pairs)
# nrow(filter(features, sl==1))
# nrow(filter(features, sl==0))
# 
# 
# ggplot(features) +
#   aes(x=shared_go_count, color=factor(sl), fill=factor(sl)) +
#   geom_histogram(alpha=0.3, binwidth=1, position="identity")
# 
# t.test(sl_pairs$shared_go_count, non_sl_pairs$shared_go_count)
# 
# library(BayesFactor)
# 
# bf = ttestBF(sl_pairs$shared_go_count, non_sl_pairs$shared_go_count)
# 
# bf2 <- ttestBF(formula=shared_go_count~sl, data=features, nullInterval = c(0, Inf))
# bf2.signed
# # 
# # 
# # 
# # 
# # ### Attempt at baysian analysis
# # 
# # set.seed(seed=1)
# # 
# # #create samples
# # sample.1 <- as.numeric(sample(sl$shared_go_count, 10)+100)
# # sample.2 <- as.numeric(sample(non_sl$shared_go_count, 8)+100)
# # 
# # sample.1 <- rnorm(30, mean(sample.1), sd(sample.1))
# # sample.2 <- rnorm(30, mean(sample.2), sd(sample.2))
# # 
# # hist(sample.1)
# # #we need a pooled data set for estimating parameters in the prior.
# # pooled <- c(sample.1, sample.2)
# # par(mfrow=c(1, 2))
# # 
# # hist(sample.1)
# # hist(sample.2)
# # 
# # likelihood <- function(parameters){
# #   mu1=parameters[1]; sig1=parameters[2]; mu2=parameters[3]; sig2=parameters[4]
# #   prod(dnorm(sample.1, mu1, sig1)) * prod(dnorm(sample.2, mu2, sig2))
# # }
# # 
# # prior <- function(parameters){
# #   mu1=parameters[1]; sig1=parameters[2]; mu2=parameters[3]; sig2=parameters[4]
# #   dnorm(mu1, mean(pooled), 1000*sd(pooled)) * dnorm(mu2, mean(pooled), 1000*sd(pooled)) * dexp(sig1, rate=0.1) * dexp(sig2, 0.1)
# # }
# # 
# # posterior <- function(parameters) {likelihood(parameters) * prior(parameters)}
# # 
# # #starting values
# # mu1 = 5; sig1 = 2; mu2 = 5; sig2 = 2
# # parameters <- c(mu1, sig1, mu2, sig2)
# # 
# # #this is the MCMC /w Metropolis method
# # n.iter <- 10000
# # results <- matrix(0, nrow=n.iter, ncol=4)
# # results[1, ] <- parameters
# # for (iteration in 2:n.iter){
# #   candidate <- parameters + rnorm(2, sd=0.5)
# #   print(candidate)
# #   print(posterior(candidate))
# #   # print(posterior(parameters))
# #   ratio <- posterior(candidate)/posterior(parameters)
# #   # print(ratio)
# #   if (runif(1) < ratio) parameters <- candidate #Metropolis modification
# #   results[iteration, ] <- parameters
# # }
# # 
# # results <- results[500:n.iter,]
# # 
# # mu1 <- results[,1]
# # mu2 <- results[,3]
# # 
# # hist(mu1 - mu2)
