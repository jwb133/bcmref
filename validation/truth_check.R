# Check that the true treatment policy effect computed by simulate_bcm_data()
# (formula with Monte Carlo ICE probabilities) matches the directly simulated
# difference in mean outcomes between arms in a very large complete dataset.
#
# Run from the package root:  Rscript validation/truth_check.R

library(bcmref)
s <- simulate_bcm_data(n_per_arm = 1e6, k0 = 0.5, p_post_ice_missing = 0,
                       seed = 99, n_truth = 1e6)
c26 <- s$complete[s$complete$visit == 26, ]
m <- tapply(c26$outcome, c26$group, mean)
v <- tapply(c26$outcome, c26$group, var)
cat("Formula truth:          ", s$true_effect[["26"]], "\n")
cat("Direct mean difference: ", m[["active"]] - m[["control"]],
    " (MC SE", sqrt(sum(v) / 1e6), ")\n")
