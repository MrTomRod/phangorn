library(ape); library(phangorn)
cat(R.version.string, "| phangorn", as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

mk <- function(nwk, states) {
  tree <- read.tree(text = nwk)
  list(tree = tree,
       data = phyDat(matrix(states, dimnames = list(tree$tip.label, NULL)),
                     type = "USER", levels = c(0, 1)))
}
anc <- function(x, type = "ACCTRAN") {
  res <- unclass(ancestral.pars(x$tree, x$data, type = type))
  m <- t(sapply(res, function(v) v[1, ]))                       # weights of state 0, state 1
  rownames(m) <- c(x$tree$tip.label, paste0("node", Ntip(x$tree) + seq_len(Nnode(x$tree))))
  colnames(m) <- c("state0", "state1")
  m
}
# number of state changes implied by a hard (0/1) reconstruction: edges whose end states differ
# (rows of m are in ape's node numbering: tips 1..n, then the internal nodes)
changes <- function(x, m) {
  st <- m[, "state1"]
  sum(st[x$tree$edge[, 1]] != st[x$tree$edge[, 2]])
}

## 1. Tree (((a,b,c),d),e); tips 0,0,1,1,0. The parsimony score is 2 (every internal node 0; changes on the
##    tip edges of c and d).
x <- mk("(((a:1,b:1,c:1):1,d:1):1,e:1);", c(0, 0, 1, 1, 0))
cat("\nparsimony score of the tree:", sankoff(x$tree, x$data), "\n")
m <- anc(x)
print(m)
cat("changes along the edges of the ACCTRAN reconstruction:", changes(x, m), "\n")

## 2. Random tree with polytomies, 300 random binary sites. For every site whose ACCTRAN reconstruction is
##    "hard" (all weights 0 or 1) count the changes along the edges and compare with the parsimony score of
##    the tree (sankoff() handles polytomies natively).
set.seed(1)
tr <- di2multi(rtree(25), tol = 0.2)
cat("\n25 tips,", Nnode(tr), "internal nodes (is.binary:", is.binary(tr), ")\n")
hard <- 0; worse <- 0; withNaN <- 0
for (i in 1:300) {
  s <- rbinom(25, 1, 0.3); if (length(unique(s)) < 2) next
  x <- list(tree = tr, data = phyDat(matrix(s, dimnames = list(tr$tip.label, NULL)),
                                     type = "USER", levels = c(0, 1)))
  m <- anc(x)
  if (anyNA(m)) { withNaN <- withNaN + 1; next }
  if (!all(m[, "state1"] %in% c(0, 1))) next            # ambiguous nodes: skip
  hard <- hard + 1
  if (changes(x, m) > sankoff(tr, x$data)) worse <- worse + 1
}
cat("sites with a hard reconstruction:", hard, "; of these, more changes than the parsimony score:", worse,
    "; sites with NaN:", withNaN, "\n")
