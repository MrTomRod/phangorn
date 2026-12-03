> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in phangorn.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `ancestral.pars(type = "ACCTRAN" / "POSTORDER")` returns non-parsimonious reconstructions on trees with polytomies

*Kind: bug fix. Development version `main` at b96ee57 (3.0.0.1); the CRAN release 2.12.1 behaves the same.*

## Summary

`ptree()` runs the bit-parallel `Fitch::traverse()` over the edge matrix, which takes consecutive rows of the postorder edge matrix as the two children of a node. That is only right for binary trees. On a tree with a polytomy some internal nodes are computed from children of other nodes, and the ACCTRAN/POSTORDER reconstruction is no longer most parsimonious; for many sites it implies more state changes than the parsimony score of the tree. There is no error or warning (older versions stopped with "Tree must be binary!", #102).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `ACCTRAN`, `polytomy`, `ptree`, `multifurcat`.

* #25 (closed): ACCTRAN with polytomies failing at the time. Answer there: "the implementation ACCTRAN is based on fitch algorithm and expects binary trees. If I find some time I will re-implement it based on sankoff to allow multifurcations." The error that flagged this case is gone, so such input now returns a wrong answer instead.
* #102 (closed): `Tree must be binary!` from `ptree`; explains that `optim.parsimony(method = "fitch")` produces polytomies for identical sequences.
* #112 / #113 (closed): unrelated matrix-shape problem in `ptree` (see write-up 01).

## Reproducer

[`reproducers/02-acctran-multifurcating.R`](reproducers/02-acctran-multifurcating.R) (needs only `ape` and `phangorn`). Part 1: tree `(((a,b,c),d),e)` with tips 0,0,1,1,0 has parsimony score 2 (all internal nodes 0). Part 2: 300 random binary sites on a random 25-tip tree with polytomies; for every site whose ACCTRAN reconstruction has only hard states the changes along the edges are counted and compared with `sankoff()`.

```r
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
```

Output on `main` (b96ee57):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

parsimony score of the tree: 2 
      state0 state1
a          1      0
b          1      0
c          0      1
d          0      1
e          1      0
node6      1      0
node7      0      1
node8      0      1
changes along the edges of the ACCTRAN reconstruction: 3 

25 tips, 21 internal nodes (is.binary: FALSE )
sites with a hard reconstruction: 244 ; of these, more changes than the parsimony score: 154 ; sites with NaN: 0 
```

Output with the fix (commit [`9780581b`](https://github.com/MrTomRod/phangorn/commit/9780581b46d8b63f629baefd34c8dbf3227c52a9), on top of the commit of write-up 01):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

parsimony score of the tree: 2 
      state0 state1
a          1      0
b          1      0
c          0      1
d          0      1
e          1      0
node6      1      0
node7      1      0
node8      1      0
changes along the edges of the ACCTRAN reconstruction: 2 

25 tips, 21 internal nodes (is.binary: FALSE )
sites with a hard reconstruction: 251 ; of these, more changes than the parsimony score: 0 ; sites with NaN: 0 
```

The same script with the CRAN release 2.12.1 gives the same output as `main`. (`state0`/`state1` are the weights of `ancestral.pars(return = "prob")`; "changes" counts edges whose end states differ.)

## Root cause

`ptree()` ([R/ancestral.R#L333-L338](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/ancestral.R#L333-L338)) calls `f$traverse(edge)` ([src/fitch64.cpp#L318-L337](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/src/fitch64.cpp#L318-L337)):

```cpp
for(int k=0; k<nl; k+=2){
  update_vector(obj->X[anc[k] - 1].data(), obj->X[desc[k] - 1].data(),
                obj->X[desc[k+1] - 1].data(), nBits, states);
}
```

so node `anc[k]` is computed from the children in rows `k` and `k+1`. For a node with three or more children the rows of consecutive nodes interleave and `desc[k+1]` belongs to another parent; the ACCTRAN pass `acctran_traverse` ([L409](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/src/fitch64.cpp#L409)) then starts from these wrong sets. (In part 1 the polytomy and its parent both get state 1: 3 changes instead of 2.) I read the C++ code but did not step through it with a debugger; the explanation follows from the code and from the observed results. In part 2 no site gave empty state sets (`NaN`).

## Fix

Commit [`9780581b46d8b63f629baefd34c8dbf3227c52a9`](https://github.com/MrTomRod/phangorn/commit/9780581b46d8b63f629baefd34c8dbf3227c52a9) ("ancestral.pars: ACCTRAN and POSTORDER for trees which are not binary"). In `ptree()`: for `!is.binary(tree)` the state sets come from a new internal function `ptree_nary()` (n-ary Fitch–Hartigan down pass: the states present in the largest number of the children's sets; ACCTRAN up pass: a node keeps only the states it shares with its parent, if any); binary trees (including unrooted binary trees, for which `ape::is.binary()` is `TRUE`) keep the bit-parallel path unchanged:

```diff
-  f <- init_fitch(data, FALSE, FALSE, m=2L)
-  f$traverse(edge)
-  tmp <- reorder(tree)$edge
-  tmp <- tmp[tmp[,2]>Ntip(tree), , drop=FALSE]
-  if(length(tmp)>0 && acctran)f$acctran_traverse(tmp)
+  # the bit-parallel traversal assumes a binary tree
+  nary <- !is.binary(tree)
+  if(nary) anc_sets <- ptree_nary(tree, data, acctran)
+  else {
+    f <- init_fitch(data, FALSE, FALSE, m=2L)
+    ...  # unchanged, re-indented
+  }
```

(plus the new function `ptree_nary()` and two lines in the result loop). Regression tests (`inst/tinytest/test_ancestral.R`): (a) the tree `(((t1,t2,t3),t4),t5)` of part 1 must give state "a" at all three internal nodes; (b) 100 random 0/1 sites on a 10-tip tree with three polytomies: for every site with a hard reconstruction the number of changes must equal `sankoff(..., site = "site")`. Both fail on the preceding commit and pass with the fix. NEWS (BUG FIXES): "ancestral.pars / anc_pars with type = "ACCTRAN" and "POSTORDER" now give a most parsimonious reconstruction for trees which are not binary (before some nodes were reconstructed from the children of other nodes)."

Judgement calls: the n-ary pass is plain R (a loop over the internal nodes), slower than the C++ path (200 tips × 5000 sites, ACCTRAN: 0.39 s for the binary tree, 0.73 s for a tree with 100 internal nodes; measured once, elapsed time) and used only for non-binary trees. An error for non-binary trees, as in earlier versions, would also be better than silent wrong output. `type = "MPR"` goes through `sankoffMPR()`; I did not examine it. `acctran()` ([R/acctran.R#L2](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/acctran.R#L2)) resolves polytomies with a random `multi2di()`; not touched.

## Tests and verification

Measured in a container (R 4.5.2, ape 5.8.1):

| state | tinytest suite: passing expectations | failures |
|---|---|---|
| `main` b96ee57 | 409 | 0 |
| after write-up 01's commit (6df42c18) | 411 | 0 |
| fix commit (9780581b) | 414 | 0 |

The three plot test files could **not** be run (`tinysnapshot`/`magick` not installable in the container); same on `main`.

Optimality, 299 random trees with polytomies (5–40 tips; 20–90 % of the internal edges collapsed; DNA with ambiguity codes or 0/1 data), checked per site pattern against `sankoff()` (unit costs):

| | `main` | fix (9780581b, includes 6df42c18) |
|---|---|---|
| ACCTRAN: the node state sets contain an assignment with exactly the `sankoff` number of changes | 7 of 299 | 299 of 299 |
| ACCTRAN: sites with a hard state at every node whose number of changes exceeds the score | 2253 of 3939 | 0 of 5321 (total changes = total score = 44 506) |
| POSTORDER: node sets contain an optimal assignment | 8 of 299 | 299 of 299 |
| runs that error (`Not a matrix.`: trees with one internal edge, see write-up 01) | 15 | 0 |

Binary trees: 300 random rooted binary trees (3–40 tips): ACCTRAN and POSTORDER (`return = "prob"` and `"phyDat"`), `fitch()` and, for 60 datasets, `ancestral.pml(type = "ml")` (with its RNG state afterwards) are `identical()` to `main` (290 of 300 for ACCTRAN; in the other 10, three-tip trees, `main` errors). The n-ary code applied to 200 random rooted binary trees gives exactly the state sets of the bit-parallel code (0 differences, ACCTRAN and POSTORDER).

## Observation, not addressed by the pull request: unrooted binary trees

For a tree whose root has three children `ape::is.binary()` is `TRUE`, so such trees stay on the bit-parallel path. There `traverse` ([src/fitch64.cpp#L326-L336](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/src/fitch64.cpp#L326-L336), the `unrooted` branch) combines the third child of the root into the set computed from the first two. The score and the ACCTRAN result are fine (on `main`: 193 random unrooted trees, always optimal; the 7 further trees, with four tips, hit the error of write-up 01), but the root's state set is sometimes a *superset* of the Fitch–Hartigan set and contains a non-optimal state. Minimal example ([`reproducers/02b-unrooted-root-state-set.R`](reproducers/02b-unrooted-root-state-set.R)); root children are a = 1, (b,c,d) = 1, e = 0, so root = 0 costs 2 changes and root = 1 costs 1, but the root set is {0, 1}:

```r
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
```

Output (identical on `main` and with the fix; the script prints its own versions):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

is.binary: TRUE | parsimony score (sankoff): 1 

POSTORDER (root = node6):
      state0 state1
a        0.0    1.0
b        0.0    1.0
c        0.0    1.0
d        0.0    1.0
e        1.0    0.0
node6    0.5    0.5
node7    0.0    1.0
node8    0.0    1.0

changes on the three root edges: root = 0 -> 2 ; root = 1 -> 1 (the subtrees below need 0 changes), so state 1 is the only optimal root state
```

Over 100 random unrooted trees the n-ary and bit-parallel node sets differ in 97 of them (684 of 63 385 node/site sets, always bit-parallel ⊇ n-ary). Using `any(tabulate(tree$edge[,1]) > 2)` instead of `!is.binary(tree)` as the criterion would send these trees through the n-ary code too; I left that alone to keep the change to non-binary trees.

## Impact

Measured with the script above: on the 5-tip example 3 changes versus the optimum 2; on a random 25-tip tree with 21 internal nodes, of 244 sites with a hard ACCTRAN reconstruction 154 imply more changes than the parsimony score (0 of 251 with the fix). Downstream, the R package treeWAS scores associations from the ACCTRAN reconstruction at the internal nodes, so its scores depend on these states for trees with polytomies.
