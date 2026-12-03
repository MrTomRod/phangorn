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
