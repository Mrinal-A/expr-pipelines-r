#Installation and set up
setwd("/home/mahe/urmi/clustering")
> if (!requireNamespace ("BiocManager", quietly = TRUE))
+ install.packages("BiocManager")
> BiocManager::install(c("tidyverse", "cluster", "factoextra"))

library(tidyverse)  # data manipulation
library(cluster)    # clustering algorithms
library(factoextra) # clustering algorithms & visualization

df <- USArrests

df <- na.omit(df) #removes missing data

df <- scale(df) #Scaling/Standardization
head(df)

distance <- get_dist(df) #computing distance matrix
fviz_dist(distance, gradient = list(low = "#00AFBB", mid = "white", high = "#FC4E07")) #visualizing distance matrix

#Kmeans clustering
k2 <- kmeans(df, centers = 2, nstart = 25)
str(k2)

k2 #print results

fviz_cluster(k2, data = df) #illustration of k = 2 clusters

df %>%
  as_tibble() %>%
  mutate(cluster = k2$cluster,
         state = row.names(USArrests)) %>%
  ggplot(aes(UrbanPop, Murder, color = factor(cluster), label = state)) +
  geom_text() #pair-wise scatter plots to illustrate teh clusters compared to orginal variables (here, UrbanPop and Murder)
  
  k3 <- kmeans(df, centers = 3, nstart = 25)
  k4 <- kmeans(df, centers = 4, nstart = 25)
  k5 <- kmeans(df, centers = 5, nstart = 25)

# plots to compare
p1 <- fviz_cluster(k2, geom = "point", data = df) + ggtitle("k = 2")
p2 <- fviz_cluster(k3, geom = "point",  data = df) + ggtitle("k = 3")
p3 <- fviz_cluster(k4, geom = "point",  data = df) + ggtitle("k = 4")
p4 <- fviz_cluster(k5, geom = "point",  data = df) + ggtitle("k = 5")

library(gridExtra)
grid.arrange(p1, p2, p3, p4, nrow = 2)

#Elbow method to determine optimal clusters
set.seed(123)

# function to compute total within-cluster sum of square 
wss <- function(k) {
  kmeans(df, k, nstart = 10 )$tot.withinss
}

# Compute and plot wss for k = 1 to k = 15
k.values <- 1:15

# extract wss for 2-15 clusters
wss_values <- map_dbl(k.values, wss)

plot(k.values, wss_values,
       type="b", pch = 19, frame = FALSE, 
       xlab="Number of clusters K",
       ylab="Total within-clusters sum of squares")

#Alternative, single step computation
#set.seed(123)
#fviz_nbclust(df, kmeans, method = "wss")

#Silhoutte method of determing optimal clusters
# function to compute average silhouette for k clusters
avg_sil <- function(k) {
  km.res <- kmeans(df, centers = k, nstart = 25)
  ss <- silhouette(km.res$cluster, dist(df))
  mean(ss[, 3])
}

# Compute and plot wss for k = 2 to k = 15
k.values <- 2:15

# extract avg silhouette for 2-15 clusters
avg_sil_values <- map_dbl(k.values, avg_sil)

plot(k.values, avg_sil_values,
       type = "b", pch = 19, frame = FALSE, 
       xlab = "Number of clusters K",
       ylab = "Average Silhouettes")

#Alternative single step
#fviz_nbclust(df, kmeans, method = "silhouette")
