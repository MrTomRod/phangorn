library(ape); library(phangorn)
cat(R.version.string, "| phangorn", as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

# 1. star tree, tips 0,0,1,1: the score of THIS tree is 2 (root = 0 or 1, two tips differ)
star <- read.tree(text = "(a:1,b:1,c:1,d:1);")
dat  <- phyDat(matrix(c(0, 0, 1, 1), dimnames = list(letters[1:4], NULL)),
               type = "USER", levels = c(0, 1))
cat("\nstar tree, tips 0,0,1,1\n")
cat("sankoff(star):          ", sankoff(star, dat), "\n")
cat("parsimony(star):        ", parsimony(star, dat), "\n")
set.seed(123)
cat("fitch(star), 8 calls (set.seed(123) before the first):", sapply(1:8, function(i) fitch(star, dat)), "\n")
cat("fitch(star) after set.seed(1), set.seed(2), set.seed(3):",
    {set.seed(1); fitch(star, dat)}, {set.seed(2); fitch(star, dat)}, {set.seed(3); fitch(star, dat)}, "\n")
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(fitch(star, dat)); u2 <- runif(1)
cat("runif(1) after set.seed(1): without the call", u1, "| after fitch():", u2, "\n")

# 2. random tree with polytomies, 200 random binary sites: per-site scores
set.seed(42)
tr <- di2multi(rtree(30), tol = 0.3)           # collapse short edges -> polytomies
cat("\n30-tip tree,", Nnode(tr), "internal nodes (binary would be 29), is.binary:", is.binary(tr), "\n")
X <- matrix(rbinom(30 * 200, 1, 0.3), nrow = 30, dimnames = list(tr$tip.label, NULL))
d <- phyDat(X, type = "USER", levels = c(0, 1))
s.exact <- sankoff(tr, d, site = "site")
f <- sapply(1:3, function(i) fitch(tr, d, site = "site"))   # 3 calls, RNG state advances
cat("sites where fitch() differs from sankoff():  call 1:", sum(f[, 1] != s.exact),
    " call 2:", sum(f[, 2] != s.exact), " call 3:", sum(f[, 3] != s.exact), "\n")
cat("sites where fitch() exceeds sankoff():", sum(f > s.exact), "\n")
cat("sum of scores: sankoff", sum(s.exact), " fitch", colSums(f), "\n")

# 3. binary trees are not affected: fitch() and sankoff() agree
tb <- rtree(30); db <- phyDat(matrix(rbinom(30 * 200, 1, 0.3), 30, dimnames = list(tb$tip.label, NULL)),
                              type = "USER", levels = c(0, 1))
cat("\nbinary tree: fitch == sankoff at all sites:", all(fitch(tb, db, "site") == sankoff(tb, db, site = "site")), "\n")
