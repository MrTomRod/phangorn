> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in phangorn.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `fitch()` on a non-binary tree returns the score of a random binary resolution (depends on the RNG state): intended?

*Kind: question, with a ready change. Development version `main` at b96ee57 (3.0.0.1); the CRAN release 2.12.1 behaves the same.*

## Summary

**This may well be intended**, so I am offering it as a question rather than as a fix. `fitch(tree, data)` resolves a tree with polytomies by `multi2di(tree)` (default `random = TRUE`) before scoring ([R/fitch64.R#L40](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/fitch64.R#L40)). The returned score is therefore the score of one *random* binary resolution: it depends on the state of R's random number generator (and the call advances it), and it can be lower than the Fitch–Hartigan score of the tree that was passed in (star tree, tips 0,0,1,1: 2 for the tree, 1 for the resolution `((a,b),(c,d))`). `parsimony()` behaves differently: for non-binary trees it switches to `sankoff()` ([R/parsimony.R#L85](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/parsimony.R#L85)), which scores the tree as given. The help page says that "The 'fitch' algorithm only works correct for binary trees" ([R/parsimony.R#L17-L20](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/parsimony.R#L17-L20)).

Why it matters downstream: code that uses the score of a user-supplied tree (e.g. to calibrate a simulation) gets results that depend on an unseeded RNG state whenever the tree has a polytomy. Is the random resolution wanted? If not, the proposed change routes non-binary trees to `sankoff()` (exact, deterministic). **It changes the returned value for non-binary trees** (from a random-resolution score to the exact score of the given tree); for binary trees nothing changes (measured below).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `fitch`, `multi2di`, `polytomy`, `ACCTRAN`; no issue is about `fitch()` resolving polytomies randomly.

* #102 (closed): explains that `optim.parsimony(method = "fitch")` produces polytomies for identical sequences and recommends `multi2di(tree) # randomly resolve polytomies` before `acctran`, i.e. random resolution is an accepted user-side workaround there; nothing about the *score*.
* #118 (closed): `acctran()` and `multi2di(resolve_random = FALSE)`. #58 (closed, "Odd behavior in fitch()"): a different problem.
* The line was added in commit [256fe198](https://github.com/KlausVigo/phangorn/commit/256fe1988dd3cdce4a3c553b82089217e898803f) ("check if trees are binary inside fitch", 2021-01-10), without a comment or issue reference.

## Reproducer

[`reproducers/03-fitch-multifurcating.R`](reproducers/03-fitch-multifurcating.R) (needs only `ape` and `phangorn`):

```r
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
```

Output on `main` (b96ee57):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

star tree, tips 0,0,1,1
sankoff(star):           2 
parsimony(star):         2 
fitch(star), 8 calls (set.seed(123) before the first): 1 2 2 2 2 2 2 2 
fitch(star) after set.seed(1), set.seed(2), set.seed(3): 1 2 1 
runif(1) after set.seed(1): without the call 0.2655087 | after fitch(): 0.9919061 

30-tip tree, 14 internal nodes (binary would be 29), is.binary: FALSE 
sites where fitch() differs from sankoff():  call 1: 81  call 2: 73  call 3: 59 
sites where fitch() exceeds sankoff(): 0 
sum of scores: sankoff 1657  fitch 1560 1564 1583 

binary tree: fitch == sankoff at all sites: TRUE 
```

Output with the proposed change (commit [`35a8880e`](https://github.com/MrTomRod/phangorn/commit/35a8880e40b5d24f9bed6e41bcb262fdfd3184f5), which sits on top of the two bug-fix commits of write-ups 01 and 02; they do not affect this script):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 

star tree, tips 0,0,1,1
sankoff(star):           2 
parsimony(star):         2 
fitch(star), 8 calls (set.seed(123) before the first): 2 2 2 2 2 2 2 2 
fitch(star) after set.seed(1), set.seed(2), set.seed(3): 2 2 2 
runif(1) after set.seed(1): without the call 0.2655087 | after fitch(): 0.2655087 

30-tip tree, 14 internal nodes (binary would be 29), is.binary: FALSE 
sites where fitch() differs from sankoff():  call 1: 0  call 2: 0  call 3: 0 
sites where fitch() exceeds sankoff(): 0 
sum of scores: sankoff 1657  fitch 1657 1657 1657 

binary tree: fitch == sankoff at all sites: TRUE 
```

The same script with the CRAN release 2.12.1 gives the same output as `main`. In the second block `fitch()` is never *higher* than `sankoff()` (a resolution can only lower the score) and differs at 59–81 of 200 sites depending on the RNG state.

## Root cause

[R/fitch64.R#L38-L40](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/fitch64.R#L38-L40):

```r
fitch <- function(tree, data, site = "pscore"){
  assert_treeish(tree)
  if(!all(is.binary(tree))) tree <- multi2di(tree)
```

The bit-parallel algorithm needs a binary tree, hence the resolution, but `multi2di()` draws random resolutions. Only `parsimony(method = "fitch")` calls `fitch()` inside the package (`optim.parsimony`, `optim.fitch` and `random.addition` call `multi2di` themselves: [R/fitch64.R#L89](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/fitch64.R#L89), [L258](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/fitch64.R#L258); those are part of the search and are not touched).

## Fix

Commit [`35a8880e40b5d24f9bed6e41bcb262fdfd3184f5`](https://github.com/MrTomRod/phangorn/commit/35a8880e40b5d24f9bed6e41bcb262fdfd3184f5) ("fitch: exact, deterministic score for trees which are not binary"). The input checks now run first, then:

```diff
 fitch <- function(tree, data, site = "pscore"){
   assert_treeish(tree)
-  if(!all(is.binary(tree))) tree <- multi2di(tree)
   assert_phyDat(data)
   site <- match.arg(tolower(site), c("pscore", "site"))
+  # the bit-parallel algorithm needs binary trees, sankoff handles polytomies
+  if(!all(is.binary(tree))) return(sankoff(tree, data, site = site))
```

`sankoff()` with unit costs is the exact Fitch–Hartigan score and accepts `multiPhylo`. The help page sentence is extended accordingly (`R/parsimony.R`, `man/parsimony.Rd`). A `multiPhylo` that contains any non-binary tree is scored entirely with `sankoff`. Regression tests (`inst/tinytest/test_parsimony.R`): the star tree has score 2 for `sankoff`, `fitch` (also 20 repeated calls, `site = "site"`) and `parsimony`; `fitch(c(tree1, tree_star), dat)` on a `multiPhylo` is `c(1, 2)`; on a 10-tip tree with three polytomies and 200 random sites `fitch` equals `sankoff` (pscore and per site). Five of these expectations fail on the preceding commit and all pass with the fix. NEWS (BUG FIXES): "fitch (and parsimony with method = "fitch") now returns the exact score for trees which are not binary, using the sankoff algorithm, instead of the score of a randomly resolved tree."

Alternatives if the random resolution is deliberate: keep it but document it, or add an argument (e.g. `resolve`) instead of changing the default; `sankoff` is slower than `fitch` but is only used for non-binary trees (binary tree, 200 tips × 5000 sites, 5 calls: 0.06 s `fitch`, 0.08 s `sankoff`; measured once).

## Tests and verification

Measured in a container (R 4.5.2, ape 5.8.1):

| state | tinytest suite: passing expectations | failures |
|---|---|---|
| `main` b96ee57 | 409 | 0 |
| fix commit (35a8880e; includes 01 and 02) | 422 | 0 |

The three plot test files could **not** be run (`tinysnapshot`/`magick` not installable in the container); same on `main`.

* Non-binary trees: 299 random trees with polytomies × data (DNA with ambiguity codes, 0/1 data): `fitch(site = "site")` differs from `sankoff` at 12 245 of 23 696 site patterns on `main` (never higher), at 0 with the change; `fitch(tree, data)` equals `sankoff` in 1 of 299 cases on `main`, in 299 of 299 with the change; `fitch()` advanced the RNG in 299 of 299 calls on `main`, in 0 with the change.
* Default behaviour for binary trees: 300 random rooted binary trees (3–40 tips): `fitch()` pscore and site scores are `identical()` to `main` (300 of 300). Unrooted binary trees (`ape::is.binary()` is `TRUE`) take the same path as before. `parsimony()` results do not change (it already used `sankoff` for non-binary trees).

## Impact

Measured with the script above: star tree — `fitch()` returns 1 or 2 depending on the RNG state (8 calls after `set.seed(123)`: `1 2 2 2 2 2 2 2`; after `set.seed(1)`, `(2)`, `(3)`: `1 2 1`) versus the exact 2; 30-tip tree with 14 internal nodes: sums over 200 sites 1560/1564/1583 versus 1657 for `sankoff`. Downstream, the R package treeWAS draws the number of substitutions of each simulated locus from the per-locus `fitch(site = "site")` scores; with a polytomy in the input tree its null simulation therefore depends on an unseeded RNG state.
