> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in phangorn.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Notes on four small problems in phangorn's parsimony / ancestral reconstruction code

These are detailed write-ups for the pull request that links here; they describe four small problems found in the development version of phangorn (`main` at b96ee57, version 3.0.0.1; the CRAN release 2.12.1 behaves the same in every case) and the changes proposed for them.
Each write-up has a self-contained reproducer (only `ape` and `phangorn` are needed) and states what was measured and what was not.

| # | item | kind | write-up | reproducer | fix commit |
|---|---|---|---|---|---|
| 1 | `ancestral.pars(type = "ACCTRAN")` fails with "Not a matrix." for trees with exactly one edge to an internal node | bug fix | [01-ptree-single-internal-edge.md](01-ptree-single-internal-edge.md) | [01-ptree-single-internal-edge.R](reproducers/01-ptree-single-internal-edge.R) | [6df42c18](https://github.com/MrTomRod/phangorn/commit/6df42c18a07623a842e73ec69b96f3bf5cf241cb) |
| 2 | ACCTRAN / POSTORDER reconstruction is not most parsimonious on trees with polytomies | bug fix | [02-acctran-multifurcating.md](02-acctran-multifurcating.md) | [02-acctran-multifurcating.R](reproducers/02-acctran-multifurcating.R) (+ [02b](reproducers/02b-unrooted-root-state-set.R): observation, not addressed) | [9780581b](https://github.com/MrTomRod/phangorn/commit/9780581b46d8b63f629baefd34c8dbf3227c52a9) |
| 3 | `fitch()` scores a *random* binary resolution of a non-binary tree | question (may be intended) | [03-fitch-multifurcating.md](03-fitch-multifurcating.md) | [03-fitch-multifurcating.R](reproducers/03-fitch-multifurcating.R) | [35a8880e](https://github.com/MrTomRod/phangorn/commit/35a8880e40b5d24f9bed6e41bcb262fdfd3184f5) |
| 4 | `ancestral.pml()` breaks exact ties between states at random (`max.col`) and uses the RNG | question / opt-in feature (may be intended) | [04-ancestral-pml-ties.md](04-ancestral-pml-ties.md) | [04-ancestral-pml-ties.R](reproducers/04-ancestral-pml-ties.R) | [72fbd5d4](https://github.com/MrTomRod/phangorn/commit/72fbd5d47a8fb1793d2aa2b2aa26ed199f367b23) |

The commits form one linear series on top of `main` (b96ee57) in the order of the table; branch `fix/ancestral-pars-ptree-acctran` ends at commit 2, branch `reference-fixes-main` at commit 4.
