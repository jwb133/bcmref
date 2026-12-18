# Small hand-made data set: 3 post-baseline visits
toy_data <- function() {
  d <- expand.grid(visit = c("w1", "w2", "w3"), id = 1:6, stringsAsFactors = FALSE)
  d$visit <- factor(d$visit, levels = c("w1", "w2", "w3"))
  d$group <- rep(c("pbo", "pbo", "pbo", "act", "act", "act"), each = 3)
  d$base <- rep(c(1, 2, 3, 1.5, 2.5, 3.5), each = 3)
  d$y <- c(1, 2, 3,  2, NA, 4,  3, 3, 3,  1, 1, NA,  2, 3, 4,  NA, NA, NA)
  d
}
toy_vars <- function() bcm_vars("id", "visit", "y", "group", "base")
