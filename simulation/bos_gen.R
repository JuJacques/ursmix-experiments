# Simulation from the BOS model (Biernacki & Jacques, 2016): a rating results from a stochastic
# binary search over {1, ..., m}. At each of the m - 1 steps, a breakpoint y is drawn uniformly in
# the current interval e, which is split into e- = {b in e : b < y}, {y} and e+ = {b in e : b > y}.
# With probability pi the comparison is perfect and the sub-interval closest to the mode mu is kept;
# otherwise a sub-interval is kept with probability proportional to its size.
rbos1 <- function(mu, p, m) {
  e <- seq_len(m)
  for (step in seq_len(m - 1)) {
    if (length(e) == 1) break
    y <- e[sample.int(length(e), 1)]
    cand <- list(e[e < y], y, e[e > y])
    cand <- cand[lengths(cand) > 0]
    if (runif(1) < p) {
      d <- sapply(cand, function(s) min(abs(s - mu)))
      e <- cand[[which.min(d)]]
    } else {
      e <- cand[[sample.int(length(cand), 1, prob = lengths(cand))]]
    }
  }
  e[1]
}
rbos <- function(n, mu, p, m) vapply(seq_len(n), function(i) rbos1(mu, p, m), numeric(1))

# S6: J items, m categories, three classes ("agree", "disagree", "uncertain"), as in S1
gen_bos <- function(n, J = 12, m = 5, prob = c(.35, .35, .30)) {
  cl <- sample.int(3, n, TRUE, prob = prob)
  MUb <- rbind(rep(c(4, 5), length.out = J), rep(c(2, 1), length.out = J), rep(3, J))
  PIb <- rbind(rep(0.7, J), rep(0.7, J), rep(0.2, J))
  Y <- matrix(NA_integer_, n, J)
  for (j in seq_len(J)) for (g in 1:3) {
    i <- which(cl == g); Y[i, j] <- as.integer(rbos(length(i), MUb[g, j], PIb[g, j], m))
  }
  list(Y = Y, cl = cl, W = NULL, Z = NULL, MU = MUb, PI = PIb)
}
