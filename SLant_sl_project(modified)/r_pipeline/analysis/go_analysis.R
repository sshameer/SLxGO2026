library(dplyr)
data_dir = '/its/home/gb293/phd/data/slorth'

organism<- 'human'
features <- read.table(sprintf('%s/training/%s_training_sl_90.csv', data_dir,organism), sep='\t', header=TRUE, fill=T, stringsAsFactors = F)

head(features)
features <- features %>%
  select(sl, shared_go_count_f, shared_go_count_p, shared_go_count_c)

get_mean_sd <- function(v) {

mean <- mean(v)
sd <- sd(v)
print(mean)
print(sd)

}


sapply(filter(features, sl=='X0'), function(cl) list(means=mean(cl,na.rm=TRUE), sds=sd(cl,na.rm=TRUE)))
sapply(filter(features, sl=='X1'), function(cl) list(means=mean(cl,na.rm=TRUE), sds=sd(cl,na.rm=TRUE)))

t.test(x = filter(features, sl=='X0')$shared_go_count_f, y = filter(features, sl=='X1')$shared_go_count_p)
t.test(x = filter(features, sl=='X0')$shared_go_count_p, y = filter(features, sl=='X1')$shared_go_count_f)
t.test(x = filter(features, sl=='X0')$shared_go_count_c, y = filter(features, sl=='X1')$shared_go_count_c)

rm(features)
