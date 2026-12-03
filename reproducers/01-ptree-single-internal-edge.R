library(ape); library(phangorn)
cat(R.version.string, "| phangorn", as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

show <- function(nwk, states) {
  tree <- read.tree(text = nwk)
  data <- phyDat(matrix(states, dimnames = list(tree$tip.label, NULL)),
                 type = "USER", levels = c(0, 1))
  cat("\n", nwk, " tips:", states, "\n")
  res <- tryCatch(ancestral.pars(tree, data, type = "ACCTRAN"),
                  error = function(e) conditionMessage(e))
  if (is.character(res)) cat("Error:", res, "\n")
  else {  # tips, then internal nodes (root = first node): weight of state 0, state 1
    nodes <- t(sapply(unclass(res), function(m) m[1, ]))
    rownames(nodes) <- c(tree$tip.label, paste0("node", Ntip(tree) + seq_len(Nnode(tree))))
    colnames(nodes) <- c("state0", "state1")
    print(nodes)
  }
}

# exactly one edge leads to an internal node (two internal nodes): fails
# (the second tree is "binary" in the unrooted sense of ape::is.binary)
show("((a:1,b:1):1,c:1);", c(0, 1, 1))
show("((a:1,b:1):1,c:1,d:1);", c(0, 1, 1, 1))
# two or more such edges: works
show("((a:1,b:1):1,(c:1,d:1):1);", c(0, 1, 1, 1))
