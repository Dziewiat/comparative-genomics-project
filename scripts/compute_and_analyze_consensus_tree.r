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


# RF matching to reference paper tree
mrp_paper_tree <- read.tree("data/mrp_paper_supertree.nwk")
mrp_paper_tree <- unroot(mrp_paper_tree)
png("results/consensus_paper_matching.png", width = 3000, height = 1000, res = 150)
VisualizeMatching(RobinsonFouldsMatching, cons, mrp_paper_tree)
dev.off()

# RF distance
n_taxa = length(cons$tip.label)
rf <- dist.topo(cons, mrp_paper_tree)
rf_norm <- rf / n_taxa

# Save
out <- c(
  paste("Tree 1:", "results/consensus_tree.tre"),
  paste("Tree 2:", "data/mrp_paper_supertree.nwk"),
  paste("Number of taxa:", n_taxa),
  paste("RF distance:", rf),
  paste("Normalized RF:", rf_norm)
)

writeLines(out, "results/consensus_paper_rf.txt")

cat("Consensus tree vs paper tree RF distance written to", "results/consensus_paper_rf.txt", "\n")


# RF matching to reference timetree
timetree <- read.tree("data/timetree_tree.nwk")
timetree <- unroot(timetree)
png("results/consensus_timetree_matching.png", width = 3000, height = 1000, res = 150)
VisualizeMatching(RobinsonFouldsMatching, cons, timetree)
dev.off()

# RF distance
n_taxa = length(cons$tip.label)
rf <- dist.topo(cons, timetree)
rf_norm <- rf / n_taxa

# Save
out <- c(
  paste("Tree 1:", "results/consensus_tree.tre"),
  paste("Tree 2:", "data/timetree_tree.nwk"),
  paste("Number of taxa:", n_taxa),
  paste("RF distance:", rf),
  paste("Normalized RF:", rf_norm)
)

writeLines(out, "results/consensus_timetree_rf.txt")

cat("Consensus tree vs timetree tree RF distance written to", "results/consensus_timetree_rf.txt", "\n")
