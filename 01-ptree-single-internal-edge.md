> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in phangorn.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `ancestral.pars(type = "ACCTRAN")` / `pace()` fail with "Not a matrix." on trees with exactly one edge to an internal node

*Kind: bug fix (one line). Development version `main` at b96ee57 (3.0.0.1); the CRAN release 2.12.1 behaves the same.*

## Summary

`ptree()` (used by `ancestral.pars()` / `anc_pars()` / `pace()` with `type = "ACCTRAN"` and `"POSTORDER"`) subsets the edge matrix with `tmp[tmp[,2] > Ntip(tree), ]`. If exactly one edge leads to an internal node (a rooted three-tip tree, or an unrooted four-tip tree with a trifurcating root) the subset has one row and R drops it to a vector; the Rcpp method `f$acctran_traverse()` then stops with `Not a matrix.`. With two or more such edges the code works. `acctran2()` already uses `drop = FALSE` for the same subset ([R/acctran.R#L9](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/acctran.R#L9)).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `ptree`, `ACCTRAN`, `Not a matrix`.

* #112 / #113 (closed): `ancestral.pars` failing in `ptree` for another matrix-vs-vector reason; fixed in c7581d5, which did not touch this line.
* #25, #102 (closed): ACCTRAN and binary trees (see the polytomy write-up, 02).

I found no report of this exact case.

## Reproducer

[`reproducers/01-ptree-single-internal-edge.R`](reproducers/01-ptree-single-internal-edge.R) (needs only `ape` and `phangorn`):

```r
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
```

Output on `main` (b96ee57):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

 ((a:1,b:1):1,c:1);  tips: 0 1 1 
Error: Not a matrix. 

 ((a:1,b:1):1,c:1,d:1);  tips: 0 1 1 1 
Error: Not a matrix. 

 ((a:1,b:1):1,(c:1,d:1):1);  tips: 0 1 1 1 
      state0 state1
a          1      0
b          0      1
c          0      1
d          0      1
node5      0      1
node6      0      1
node7      0      1
```

Output with the fix (commit [`6df42c18`](https://github.com/MrTomRod/phangorn/commit/6df42c18a07623a842e73ec69b96f3bf5cf241cb)):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

 ((a:1,b:1):1,c:1);  tips: 0 1 1 
      state0 state1
a          1      0
b          0      1
c          0      1
node4      0      1
node5      0      1

 ((a:1,b:1):1,c:1,d:1);  tips: 0 1 1 1 
      state0 state1
a          1      0
b          0      1
c          0      1
d          0      1
node5      0      1
node6      0      1

 ((a:1,b:1):1,(c:1,d:1):1);  tips: 0 1 1 1 
      state0 state1
a          1      0
b          0      1
c          0      1
d          0      1
node5      0      1
node6      0      1
node7      0      1
```

The same script with the CRAN release 2.12.1 gives the same output as `main` (both failing trees give `Error: Not a matrix.`).

## Root cause

[R/ancestral.R#L336-L338](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/ancestral.R#L336-L338):

```r
tmp <- reorder(tree)$edge
tmp <- tmp[tmp[,2]>Ntip(tree),]
if(length(tmp)>0 && acctran)f$acctran_traverse(tmp)
```

`tmp[ , ]` without `drop = FALSE` returns an integer vector if one row matches. `length(tmp) > 0` does not guard against that, and `acctran_traverse(Fitch*, const IntegerMatrix&)` ([src/fitch64.cpp#L409](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/src/fitch64.cpp#L409)) raises `Rcpp::not_a_matrix`.

## Fix

Commit [`6df42c18a07623a842e73ec69b96f3bf5cf241cb`](https://github.com/MrTomRod/phangorn/commit/6df42c18a07623a842e73ec69b96f3bf5cf241cb) ("ptree: keep the edge matrix a matrix with only two internal nodes"):

```diff
-  tmp <- tmp[tmp[,2]>Ntip(tree),]
+  tmp <- tmp[tmp[,2]>Ntip(tree), , drop=FALSE]
```

Regression test (`inst/tinytest/test_ancestral.R`): `anc_pars(tree, dat, type = "ACCTRAN")` for `((t1,t2),t3)` with tips a,a,t must return an `ancestral` object with the node probabilities `c(0.5, 0.5, 1, 0)`. On `main` the test file stops with `Error: Not a matrix.`; with the fix it passes. NEWS (BUG FIXES, 3.0.0): "ancestral.pars / anc_pars with type = "ACCTRAN" no longer fail for a tree with only two internal nodes (e.g. ((a,b),c))."

## Tests and verification

Measured in a container (R 4.5.2, ape 5.8.1), every `inst/tinytest/test_*.R` run with `tinytest::run_test_file(at_home = TRUE)`:

| state | passing expectations | failures |
|---|---|---|
| `main` b96ee57 | 409 | 0 |
| fix commit (6df42c18) | 411 | 0 |

* The three plot test files (`test_plot_ancestral.R`, `test_plot_networx.R`, `test_plot_pml.R`) could **not** be run: they need `tinysnapshot`, which needs `magick` (not installable in the container). Other optional tests that need `Biostrings`/`apex` also skipped their optional parts; identical on `main` and with the fix.
* Default behaviour elsewhere: for 300 random rooted binary trees (3–40 tips, DNA with ambiguity codes and 0/1 data), `ancestral.pars()` with ACCTRAN (`return = "prob"` and `"phyDat"`) is `identical()` to `main` in 290 cases; in the remaining 10 (three-tip trees) `main` errors and the fix returns a result. POSTORDER, `fitch()` (pscore, site) are identical in 300 of 300.

## Impact

A crash (no wrong result) for trees with two internal nodes. Downstream, the R package treeWAS calls `pace(tree, data, type = "ACCTRAN")` for the phenotype inside `try()` and silently falls back to `MPR` when this error occurs.
