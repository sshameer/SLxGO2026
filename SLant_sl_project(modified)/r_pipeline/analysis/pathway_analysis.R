
library(dplyr)

df <- read.csv('~/lustre/phd/data/training/human_full_features_sl.csv', sep='\t') %>%
   select(shortest_path, sl) 



print(mean(filter(df, sl==1)$shortest_path))
print(sd(filter(df, sl==1)$shortest_path))

print(mean(filter(df, sl==0)$shortest_path))
print(sd(filter(df, sl==0)$shortest_path))