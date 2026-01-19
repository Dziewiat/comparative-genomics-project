library(TreeDist)
library(TreeTools)
library(ape)

trees <- read.tree("processed_data/gene_trees.tre")                 # reads a file with many Newick trees
cons <- consensus(trees, p=0.5)                                     # majority-rule

bs_counts <- prop.clades(cons, trees)  # returns counts (integer number of trees supporting clade)
n_trees <- length(trees)
bs_percent <- round(100 * bs_counts / n_trees, 1)  # percent with one decimal

# Attach as node labels (useful for plotting and writing out)
cons$node.label <- as.character(bs_percent)
write.tree(cons, file="results/consensus_tree.tre")

# Plot consensus tree with bootstrap values
png("results/consensus_bootstrap.png", width = 1500, height = 1000, res = 150)
plot(cons, main = paste0("Consensus tree (p=", 0.5, "), n = ", n_trees, " gene trees"))
nodelabels(text = cons$node.label, frame = "none", adj = c(1.2, -0.2), cex=0.8)
dev.off()

# # RF matching to original tree
# original_tree <- read.tree(text = "(YALI,(DEHA,(((SAKL,KLTH),(KLLA,ERGO)),(ZYRO,(SACE,CAGL)))))1;")
# png("consensus_matching.png", width = 3000, height = 1000, res = 150)
# VisualizeMatching(RobinsonFouldsMatching, cons, original_tree)
# dev.off()
