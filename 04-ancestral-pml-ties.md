> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in phangorn.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `ancestral.pml(type = "ml")`: hard states of exactly tied posteriors are chosen at random (`max.col`) and consume random numbers: intended? Opt-in deterministic option?

*Kind: question / feature request, with a ready change. Development version `main` at b96ee57 (3.0.0.1); the CRAN release 2.12.1 behaves the same.*

## Summary

**The current behaviour may be intended** (random tie-breaking is unbiased between equally supported states), so this is offered as a question. For non-DNA data `ancestral.pml()` turns the posterior matrix into hard states with `pos[max.col(tmp)]` ([R/ancestral.R#L166](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/ancestral.R#L166)); the same pattern is in `highest_state()` ([R/ancestral_generics.R#L160](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/ancestral_generics.R#L160)) and in `joint_pml()` ([R/joint_ASR.R#L44](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/joint_ASR.R#L44), [L50](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/joint_ASR.R#L50)). `max.col()` defaults to `ties.method = "random"`, so with (numerically) equal posteriors, e.g. the root of `((a,b),(c,d))` with tips 0,0,1,1 under equal base frequencies, the hard state depends on the RNG state and the call advances the RNG. Results are then not reproducible without a `set.seed()` right before the call, and the call changes the random numbers the user draws afterwards.

Proposed: an opt-in, `options(phangorn.ties = "first")`, which takes the first of the tied states (same tolerance as `max.col`) and does not use the RNG. **The default (random tie-breaking) is unchanged**: with the option unset the code calls `max.col()` exactly as before (verified below). If you prefer an argument (e.g. `ancestral.pml(..., ties = "first")`) or no such feature at all, that is fine.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `ancestral.pml`, `max.col`, `tie`, `random`; nothing about tie-breaking. Possibly adjacent: #176 (NaN posteriors in `ancestral.pml`, fixed in the development version), #131 / #132 (usage questions). The ancestral reconstruction interface is being reworked in 3.0 (`anc_pml` / `anc_pars`), so the right place for such an option may differ from what I chose.

## Reproducer

[`reproducers/04-ancestral-pml-ties.R`](reproducers/04-ancestral-pml-ties.R) (needs only `ape` and `phangorn`). The posterior of the root is exactly 0.5/0.5; the hard state is printed for different `set.seed()` values, for `ancestral.pml()` and for the joint reconstruction used by `anc_pml()`. The `options(phangorn.ties = "first")` part has an effect only with the proposed change.

```r
library(ape); library(phangorn)
cat(R.version.string, "| phangorn", as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

tree <- read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
data <- phyDat(matrix(c(0, 0, 1, 1), dimnames = list(letters[1:4], NULL)),
               type = "USER", levels = c(0, 1))
fit <- pml(tree, data)                       # defaults: equal base frequencies, JC-like rate matrix

# posterior of the root (columns = states "0", "1"): tied by symmetry
print(round(ancestral.pml(fit, type = "ml", return = "prob")[[5]], 6))   # element 5 = root (tips are 1..4)

# hard state of the root (1 = state "0", 2 = state "1") for different RNG states
root <- function() ancestral.pml(fit, type = "ml", return = "phyDat")[[5]]
cat("\nroot state, set.seed(1..8):",
    sapply(1:8, function(s) { set.seed(s); root() }), "\n")

# the call consumes random numbers: the next runif() depends on whether it was called
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(root()); u2 <- runif(1)
cat("runif(1) after set.seed(1): without the call", u1, "| after ancestral.pml:", u2, "\n")

# joint reconstruction used by anc_pml()
joint <- function() as.character(anc_pml(fit)$state)[1]
cat("\nanc_pml() state of the root node, set.seed(1..8):", sapply(1:8, function(s) { set.seed(s); joint() }), "\n")

# with options(phangorn.ties = "first") (only has an effect with the proposed change)
options(phangorn.ties = "first")
cat("\nwith options(phangorn.ties = 'first'), set.seed(1..8):",
    sapply(1:8, function(s) { set.seed(s); root() }), "\n")
cat("anc_pml() state of the root node:", sapply(1:8, function(s) { set.seed(s); joint() }), "\n")
set.seed(1); invisible(root()); u3 <- runif(1)
cat("runif(1) after the call:", u3, "\n")
```

Output on `main` (b96ee57):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 
     [,1] [,2]
[1,]  0.5  0.5

root state, set.seed(1..8): 2 2 2 1 2 1 1 2 
runif(1) after set.seed(1): without the call 0.2655087 | after ancestral.pml: 0.3721239 

anc_pml() state of the root node, set.seed(1..8): 1 0 0 1 0 0 1 1 

with options(phangorn.ties = 'first'), set.seed(1..8): 2 2 2 1 2 1 1 2 
anc_pml() state of the root node: 1 0 0 1 0 0 1 1 
runif(1) after the call: 0.3721239 
```

Output with the proposed change (commit [`72fbd5d4`](https://github.com/MrTomRod/phangorn/commit/72fbd5d47a8fb1793d2aa2b2aa26ed199f367b23), the head of the series; it sits on top of the commits of write-ups 01–03, which do not affect this script):

```
R version 4.5.2 (2025-10-31) | phangorn 3.0.0.1 | ape 5.8.1 
     [,1] [,2]
[1,]  0.5  0.5

root state, set.seed(1..8): 2 2 2 1 2 1 1 2 
runif(1) after set.seed(1): without the call 0.2655087 | after ancestral.pml: 0.3721239 

anc_pml() state of the root node, set.seed(1..8): 1 0 0 1 0 0 1 1 

with options(phangorn.ties = 'first'), set.seed(1..8): 1 1 1 1 1 1 1 1 
anc_pml() state of the root node: 0 0 0 0 0 0 0 0 
runif(1) after the call: 0.2655087 
```

The same script with the CRAN release 2.12.1 gives the same output as `main` (the option is ignored). Note that without the option the output with the change is identical to `main`, including the `runif` values.

## Root cause

[R/ancestral.R#L166](https://github.com/KlausVigo/phangorn/blob/b96ee57ee754edce86a4393e3df918bc775da10e/R/ancestral.R#L166) (inside `ancestral.pml()`, non-DNA branch):

```r
tmp_max  <- pos[max.col(tmp)]
```

`max.col(m, ties.method = "random")` breaks ties within a relative tolerance of 1e-5 of the row maximum using `unif_rand()` (see `?max.col`). `ancestral.pml` / `highest_state` / `joint_pml` all go through it; the DNA branch (`p2dna`) does not.

## Fix

Commit [`72fbd5d47a8fb1793d2aa2b2aa26ed199f367b23`](https://github.com/MrTomRod/phangorn/commit/72fbd5d47a8fb1793d2aa2b2aa26ed199f367b23) ("ancestral: option phangorn.ties for deterministic hard states"). A small internal function `max_col()` (`R/ancestral_generics.R`) calls `max.col()` unless `getOption("phangorn.ties") == "first"`; then it returns the first column that is within `1e-5 * max|row|` of the running maximum (`NA` rows give `NA`, as `max.col`). It replaces `max.col` in `ancestral.pml()`, `highest_state()` (so also `ancestral.pars` / `anc_pars`) and the two calls in `joint_pml()` (`anc_pml`). `joint_sankoff()` (used by `parsimony_edgelength`) also uses `max.col` and is not covered. Roxygen text and `man/ancestral.pml.Rd` describe the option; NEWS (NEW FEATURES): "options(phangorn.ties = "first") makes the hard states assigned to the nodes by ancestral.pml / anc_pml and ancestral.pars / anc_pars deterministic: among equally probable states the first is chosen instead of a random one, so the result no longer depends on the state of the random number generator. The default is unchanged."

Regression tests (`inst/tinytest/test_ancestral.R`), with the option set: the root state of `((t1,t2),(t3,t4))` (tips a,a,t,t) is the first state for 20 seeds; `ancestral.pml()` leaves the RNG untouched; the joint reconstruction of `anc_pml()` is the same for 20 seeds. All three fail on the preceding commit and pass with the change.

Judgement calls: a global option reaches calls made inside other packages, an argument would be the more conventional interface; "first" is arbitrary, the point is determinism; the R-level tolerance logic is slower than `max.col`'s C code (irrelevant for tied rows only, but it runs for every row when the option is set).

## Tests and verification

Measured in a container (R 4.5.2, ape 5.8.1):

| state | tinytest suite: passing expectations | failures |
|---|---|---|
| `main` b96ee57 | 409 | 0 |
| fix commit (72fbd5d4; includes 01–03) | 425 | 0 |

The three plot test files could **not** be run (`tinysnapshot`/`magick` not installable in the container); same on `main`.

* Default unchanged: for 60 random datasets (4–12 tips, binary and 3-state data, with `set.seed()` before each call) `ancestral.pml(type = "ml", return = "phyDat")` and the RNG state after the call are `identical()` to `main` (60 of 60); the ACCTRAN / POSTORDER results on 300 random rooted binary trees are identical as well (see write-ups 01 and 02).
* With the option, for 300 random datasets (4–25 tips, 2 or 3 states, some with NA as a state, some with polytomies) the hard states of `ancestral.pml(return = "phyDat")` and of a re-implementation of "first among the tied maximum probabilities" on `return = "prob"` are `identical()`. This checks the helper against an independent implementation of the same rule, not against `max.col`.

## Impact

Measured with the script above: root state with `set.seed(1..8)`: `2 2 2 1 2 1 1 2` (default) versus `1 1 1 1 1 1 1 1` with the option; after `set.seed(1)`, `runif(1)` is 0.2655 without the call and 0.3721 after `ancestral.pml()` (0.2655 with the option). Ties only occur in symmetric situations. Downstream, the R package treeWAS reconstructs discrete characters with `ancestral.pml(type = "ml", return = "phyDat")`; there a tie makes the reconstruction (and everything computed from it) depend on the RNG state at that point.
