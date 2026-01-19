library(ape)
library(phangorn)

# Load gene family trees
trees <- read.tree("processed_data/gene_trees.tre")
trees <- unroot(trees)

# Convert internal branches into binary character matrices
splits <- prop.part(trees)
mrp_matrix <- as.matrix(splits)
# print(mrp_matrix)

# Infer the supertree using parsimony
mrp_data <- phyDat(mrp_matrix, type = "USER", levels = c(0, 1))
supertree <- pratchet(mrp_data)

# Refine
supertree <- acctran(supertree, mrp_data)

# Plot and save
png("results/supertree.png", width = 1500, height = 1000, res = 150)
plot(supertree, cex = 0.7)
write.tree(supertree, file = "results/supertree_mrp.tre")
dev.off()
