## Observation (not addressed by the pull request): unrooted binary trees (root with three children).
library(ape); library(phangorn)
cat(R.version.string, "| phangorn", as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

tree <- read.tree(text = "(a:1,((b:1,c:1):1,d:1):1,e:1);")   # root has three children; is.binary() is TRUE
data <- phyDat(matrix(c(1, 1, 1, 1, 0), dimnames = list(letters[1:5], NULL)),
               type = "USER", levels = c(0, 1))
cat("\nis.binary:", is.binary(tree), "| parsimony score (sankoff):", sankoff(tree, data), "\n")

## state sets of the nodes after the down pass (POSTORDER); columns: weight of state 0, state 1
po <- t(sapply(unclass(ancestral.pars(tree, data, "POSTORDER")), function(m) m[1, ]))
dimnames(po) <- list(c(tree$tip.label, paste0("node", Ntip(tree) + seq_len(Nnode(tree)))), c("state0", "state1"))
cat("\nPOSTORDER (root = node6):\n"); print(po)

## number of changes if the root is forced to state 0 / state 1 (root children: a = 1, (b,c,d) = 1, e = 0)
cost <- function(root) {
  # a, e: tips; node (b,c),d = state 1 (best for its subtree, 0 changes below it)
  child <- c(a = 1, node = 1, e = 0)
  sum(child != root)
}
cat("\nchanges on the three root edges: root = 0 ->", cost(0), "; root = 1 ->", cost(1),
    "(the subtrees below need 0 changes), so state 1 is the only optimal root state\n")
