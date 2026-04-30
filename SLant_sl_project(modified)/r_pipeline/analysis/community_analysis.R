
library(ggplot2)
library(ggthemes)
library(ggraph)
library(igraph)
library(dplyr)


data_dir <- '/home/g/gb/gb293/phd/data/slorth'
community_edges_raw <- read.table(sprintf('%s/training/%s_full_features.csv', data_dir, 'human'), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)


community_edges <- community_edges_raw %>%
  rowwise() %>%
  mutate(c_min=min(community1, community2), c_max=max(community1, community2)) %>%
  select(-community1, -community2) %>%
  rename(community1=c_min, community2=c_max)%>%
  select(community1, community2, sl) %>%
  mutate(link=sprintf('%s - %s', community1, community2)) %>%
  mutate(link = factor(link)) %>%
  filter(sl==1) %>%
  na.omit()

community_edges <- within(community_edges, 
                   link <- factor(link, 
                                  levels=names(sort(table(link),
                                                    decreasing=TRUE))))
      
edges_count <- community_edges %>%
  group_by(community1, community2, sl) %>%
  summarize(count=n()) %>%
  as.data.frame()

edges_count

g <- graph_from_data_frame(edges_count)
V(g)$community <- V(g)$name

i_dot <- ggraph(g, 'linear', circular=T) +
  geom_edge_arc(aes(width=count, edge_alpha = count, colour=count),show.legend=F) +
  geom_edge_loop(aes(width=count, edge_alpha = count, colour=count, strength=0.3, direction=90), show.legend=F) +
  geom_node_point(aes(color=community),size=3) +
  geom_node_label(aes(label=community),size=3, 
                  label.size=0, nudge_y = 0.095,  label.padding = unit(0., "lines"), alpha=0) +
  theme_graph(background=NA) +
  xlim(-1.7,1.7) +
  ylim(-1.7,1.7) +
  coord_fixed()

i_dot

community_bar <- ggplot(community_edges) +
  aes(link) +
  geom_bar(fill='cornflowerblue', alpha=0.5) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 65)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

ggsave('results/recent/community_bar.pdf', community_bar)
  
# go communities

go_communities <- community_edges_raw %>%
  select(community1, community2, go_terms_p1, go_terms_p2, sl) %>%
  filter(sl==1)
  
go1 <- go_communities %>%
  select(community1, go_terms_p1) %>%
  rename(community=community1, go_terms_p=go_terms_p1)
go2 <- go_communities %>%
  select(community2, go_terms_p2) %>%
  rename(community=community2, go_terms_p=go_terms_p2)
go_join <- rbind(go1, go2)

go <- go_join %>% 
  select(community, go_terms_p) %>%
  group_by(community) %>% 
  mutate(community_go = paste0(go_terms_p, collapse = ", ")) %>%
  select(community, community_go) %>%
  na.omit() %>%
  distinct()

go_names <- read.csv(sprintf('%s/go_terms/go_term_names.csv', data_dir), sep=',', stringsAsFactors = F)


get_top_go_in_community <- function(community_id) {
  
go <- strsplit(filter(go, community==community_id)$community_go, ', ')
go_df <- data.frame(sort(table(go),decreasing = T))
head(go_df)

go_df <- go_df %>%
  mutate(proportion=Freq/sum(go_df$Freq)) %>%
  left_join(go_names, by=c('go'= 'id'))

go_df <-go_df %>%
  select(name, Freq, proportion) %>%
  head(4)

return(go_df)
}

top_c2 <- paste('- ', get_top_go_in_community(2)$name, collapse = '\n')
top_c3 <- paste('- ', get_top_go_in_community(3)$name, collapse = '\n')
top_c9 <- paste('- ', get_top_go_in_community(9)$name, collapse = '\n')
top_c15 <- paste('- ', get_top_go_in_community(15)$name, collapse = '\n')



i_dot +
  annotate("text", x = 0.5, y = 1.20, label = paste(top_c2), size=2, color='grey', hjust = 0 ) +
  annotate("text", x = 0.85, y = 0.82, label = paste(top_c3), size=2, color='grey', hjust = 0 ) +
  annotate("text", x = 0.40, y = -1.10, label = paste(top_c9), size=2, color='grey', hjust = 0 ) +
  annotate("text", x = -1.00, y = -0.38, label = paste(top_c15), size=2, color='grey', hjust = 1 )



