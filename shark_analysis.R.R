#Import libraries
library(Momocs)
library(vegan)
set.seed(2026)

#Import data and images
data <-read.csv("tooth_metadata.csv")
paths <- paste0("silhouettes/",data$tooth_id,".jpg")
images <- import_jpg(paths)
teeth <- Out(images, fac = data)

#Standardize 
teeth_std <- teeth %>%
  coo_scale() %>%
  coo_center() %>%
  coo_sample(400) %>%
  coo_slidedirection("down")
stack(teeth_std)

#Elliptical Fourier Analysis and PCA
calibrate_harmonicpower_efourier(teeth_std,nb.h=40)
cal <- calibrate_harmonicpower_efourier(teeth_std, nb.h = 40)
cal$minh
teeth_efa <- teeth_std %>%
  efourier(nb.h=10, norm = FALSE)
teeth_pca <- PCA(teeth_efa)
png("figures/pca_group.png", width = 2000, height = 1600, res = 250)
plot_PCA(teeth_pca,~group)
dev.off()
png("figures/pca_position.png", width = 2000, height = 1600, res = 250)
plot_PCA(teeth_pca,~position)
dev.off()

#Permutation Testing
perm <- adonis2(teeth_efa$coe~group*position,
  data = data,
  method = "euclidean",
  permutations = 9999,
  by = "terms")
perm

dist_teeth <- dist(teeth_efa$coe)
disp_group <- betadisper(dist_teeth, data$group)
permutest(disp_group, permutations = 9999)

disp_position <- betadisper(dist_teeth, data$position)
permutest(disp_group, permutations = 9999)

#Pairwise Testing
#Pairwise between hastalis and hubbelli
keep1 <- data$group %in% c("hastalis", "hubbelli") 

pair1 <- adonis2(teeth_efa$coe[keep1, ] ~ position + group,
                 data = data[keep1, ],
                 method = "euclidean",
                 permutations = 9999,
                 by = "terms")
pair1
#Pairwise between hastalis and modern
keep2 <- data$group %in% c("hastalis", "modern")
pair2 <- adonis2(teeth_efa$coe[keep2, ] ~ position + group,
                 data = data[keep2,],
                 method = "euclidean",
                 permutations = 9999,
                 by = "terms")
pair2
#Pairwise between hubbelli and modern
keep3 <- data$group %in% c("hubbelli", "modern")
pair3 <- adonis2(teeth_efa$coe[keep3, ] ~ position + group,
                 data = data[keep3,],
                 method = "euclidean",
                 permutations = 9999,
                 by = "terms")
pair3
p_raw <- c(pair1["group", "Pr(>F)"], pair2["group", "Pr(>F)"], pair3["group", "Pr(>F)"])
p.adjust(p_raw, method = "bonferroni")

#distances between group mean shapes + bootstrap
coe <- teeth_efa$coe
# Function: mean shape of each group, averaging anterior and lateral equally.
group_means <- function(rows) {
  sapply(c("hastalis", "hubbelli", "modern"), function(g) {
    ant <- rows[data$group[rows] == g & data$position[rows] == "anterior"]
    lat <- rows[data$group[rows] == g & data$position[rows] == "lateral"]
    (colMeans(coe[ant, ]) + colMeans(coe[lat, ])) / 2
  })
}

# Function: the three distances between group means
group_dists <- function(rows) {
  M <- group_means(rows)   # one column per group
  c(hastalis_hubbelli = sqrt(sum((M[, "hastalis"] - M[, "hubbelli"])^2)),
    hubbelli_modern   = sqrt(sum((M[, "hubbelli"] - M[, "modern"])^2)),
    hastalis_modern   = sqrt(sum((M[, "hastalis"] - M[, "modern"])^2)))
}

# Observed distances, using all 135 teeth
obs <- group_dists(1:nrow(data))
obs

# Bootstrap: resample teeth with replacement WITHIN each group x position,
# recompute the distances, repeat 2000 times
set.seed(2026)
cells <- split(1:nrow(data), paste(data$group, data$position))
boot <- t(replicate(2000, {
  rows <- unlist(lapply(cells, function(ix) ix[sample(length(ix), replace = TRUE)]))
  group_dists(rows)
}))

# 95% confidence intervals for each distance
apply(boot, 2, quantile, c(0.025, 0.975))

# Main hypothesis: is hubbelli->modern bigger than hastalis->hubbelli?
diff_boot <- boot[, "hubbelli_modern"] - boot[, "hastalis_hubbelli"]
obs["hubbelli_modern"] - obs["hastalis_hubbelli"]   
quantile(diff_boot, c(0.025, 0.975))                 
mean(diff_boot > 0)  

png("figures/bootstrap.png", width = 2000, height = 1600, res = 250)
boxplot(boot[, 1:2], names = c("hastalis -> hubbelli", "hubbelli -> modern"),
        ylab = "Distance between mean shapes")
points(1:2, obs[1:2], pch = 19, col = "red")
dev.off()





