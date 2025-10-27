# Exercise 2.2 — Other Divergence Measures
f(y) ~ N(mu_f, sigma_f^2)
g(y) ~ N(mu_g, sigma_g^2)

### (a) Plot the two normal densities (UNCHANGED)

# Define a few sets of (mu, sigma) values to compare
param_sets <- list(
  list(mu_f = 0,  sigma_f = 1,   mu_g = 2,  sigma_g = 1.5),
  list(mu_f = -2, sigma_f = 0.8, mu_g = 2,  sigma_g = 1),
  list(mu_f = 0,  sigma_f = 1,   mu_g = 0,  sigma_g = 2),
  list(mu_f = 1,  sigma_f = 0.5, mu_g = -1, sigma_g = 1.5)
)

# Make an x-axis wide enough to cover all possible curves
x <- seq(-8, 8, by = 0.01)

# Loop through parameter sets and plot each pair
par(mfrow = c(2, 2))  # 2x2 panel layout
for (p in param_sets) {
  f <- dnorm(x, mean = p$mu_f, sd = p$sigma_f)
  g <- dnorm(x, mean = p$mu_g, sd = p$sigma_g)
  
  plot(x, f, type = "l", lwd = 2, col = "blue",
       xlab = "y", ylab = "Density",
       main = paste0("µ_f=", p$mu_f, ", σ_f=", p$sigma_f,
                     " | µ_g=", p$mu_g, ", σ_g=", p$sigma_g))
  lines(x, g, col = "red", lwd = 2, lty = 2)
  legend("topright", legend = c("f(y)", "g(y)"),
         col = c("blue", "red"), lty = c(1, 2), lwd = 2)
}

### (b) Interactive exploration using manipulate

# Make sure manipulate is available
if (!requireNamespace("manipulate", quietly = TRUE)) {
  install.packages("manipulate")
}
library(manipulate)

# Interactive plot for divergence exploration
manipulate({
  
  y <- seq(-8, 8, by = 0.01)
  f <- dnorm(y, mean = mu_f, sd = sigma_f)
  g <- dnorm(y, mean = mu_g, sd = sigma_g)
  
  # Compute divergence-like quantities
  log_ratio <- log(f / g)
  abs_diff  <- abs(f - g)
  
  # Set up plotting area
  par(mfrow = c(1, 2))
  
  # Plot 1: the two densities
  plot(y, f, type = "l", col = "blue", lwd = 2, ylim = c(0, max(f, g)),
       main = "f(y) and g(y)", xlab = "y", ylab = "Density")
  lines(y, g, col = "red", lwd = 2, lty = 2)
  legend("topright", legend = c("f(y)", "g(y)"),
         col = c("blue", "red"), lty = c(1, 2), lwd = 2)
  
  # Plot 2: divergence measures (log-ratio and |f - g|)
  plot(y, log_ratio, type = "l", col = "darkgreen", lwd = 2,
       main = "log(f/g) and |f - g|", xlab = "y", ylab = "")
  lines(y, abs_diff, col = "purple", lwd = 2, lty = 2)
  legend("topright", legend = c("log(f/g)", "|f - g|"),
         col = c("darkgreen", "purple"), lty = c(1, 2), lwd = 2)
  
}, 
mu_f = slider(-5, 5, initial = 0, step = 0.1, label = "µ_f"),
sigma_f = slider(0.2, 3, initial = 1, step = 0.1, label = "σ_f"),
mu_g = slider(-5, 5, initial = 2, step = 0.1, label = "µ_g"),
sigma_g = slider(0.2, 3, initial = 1.5, step = 0.1, label = "σ_g")
)

## (c) Cross-Entropy and Total Variation

# simple trapezoid rule for numeric integral
trapz <- function(x, y) sum((head(y, -1) + tail(y, -1)) * diff(x) / 2)

# compute cross-entropy, total variation and KL for ref
measures_c <- function(mu_f, sigma_f, mu_g, sigma_g) {
  y <- seq(-8, 8, by = 0.01)
  f <- dnorm(y, mean = mu_f, sd = sigma_f)  # true density f
  g <- dnorm(y, mean = mu_g, sd = sigma_g)  # model density g
  
  eps <- .Machine$double.eps
  fr <- pmax(f, eps)
  gr <- pmax(g, eps)
  
  # Cross-Entropy H(f,g) = -∫ f log g
  H_cross <- -trapz(y, f * log(gr))
  
  # Total Variation TV = (1/2) ∫ |f - g|
  TV <- 0.5 * trapz(y, abs(f - g))
  
  # KL(f||g) = ∫ f log(f/g)
  KL_fg <- trapz(y, f * log(fr / gr))
  
  c(CrossEntropy = H_cross, TotalVariation = TV, KL_f_g = KL_fg)
}

# test some parameter sets
param_sets <- list(
  c(mu_f = 0,  sigma_f = 1,   mu_g = 0,  sigma_g = 1),    # same
  c(mu_f = 0,  sigma_f = 1,   mu_g = 2,  sigma_g = 1),    # mean shift
  c(mu_f = 0,  sigma_f = 1,   mu_g = 0,  sigma_g = 2),    # wider g
  c(mu_f = -1, sigma_f = 0.7, mu_g = 1,  sigma_g = 1.4)   # both differ
)

results_c <- do.call(rbind, lapply(param_sets, function(p) {
  unlist(c(p, measures_c(p["mu_f"], p["sigma_f"], p["mu_g"], p["sigma_g"])))
}))

results_c <- as.data.frame(results_c)

cat("\n(c) Cross-Entropy and Total Variation (with KL for ref)\n")
print(round(results_c, 4))

#(d) short explanation

## - Cross-Entropy shows how much “cost” it takes to code f with model g.
##   if f and g are the same → cross entropy is small (close to entropy of f).
##   if g is bad → cross entropy gets bigger.
##
## - Total Variation (TV) just shows how far apart the two curves are.
##   it’s between 0 and 1.  0 = same, close to 1 = very different.
##   it’s easy to understand and not crazy big like KL sometimes.
##
## - KL(f||g) gets very big if g is small where f is not (so it can explode).
##   it’s good to check model fit but not really a nice “distance”.
##
## Look at the numbers we printed:
## * when µf=µg and σf=σg (first row) → all are ~0 → so they agree.
## * when means/σ differ → KL jumps a lot, cross entropy also goes up,
##   and TV only changes a bit but stays in [0,1].
##
## So yeah, Cross-Entropy and TV are kinda smoother and easier to read.
## KL is more sensitive (and sometimes too harsh).
## if you just wanna see “how different are they”, TV is maybe better.
## if you wanna measure info loss or model performance, then KL / CE
## make more sense.
# ne positve thing about KL
  ##   -> it’s based on information theory, so it has a clear meaning:
  ##      it tells you exactly how much extra info (or bits) you need
  ##      when using g instead of the true f.
  ##   that’s why KL is super popular in stats and machine learning.

# Task 2.3 c)
## data from (a) and (b)
x_a <- c(3, 1, 2, 2)          # (a)
x_b <- rep(x_a, 4)            # (b): repeat 4 times

## likelihood and log-likelihood for a poisson sample
lik_poiss <- function(lambda, x) prod(dpois(x, lambda))                 # L(λ|x)
loglik_poiss <- function(lambda, x) sum(dpois(x, lambda, log = TRUE))   # ℓ(λ|x)

## grid of lambda values
lam <- seq(0.5, 5, by = 0.01)

## compute curves
L_a  <- sapply(lam, lik_poiss, x = x_a)
L_b  <- sapply(lam, lik_poiss, x = x_b)       # = (L_a)^4   (because sample repeated)
ll_a <- sapply(lam, loglik_poiss, x = x_a)
ll_b <- sapply(lam, loglik_poiss, x = x_b)    # = 4 * ll_a

## plots: likelihood (left) and log-likelihood (right)
par(mfrow = c(1, 2))
plot(lam, L_a, type = "l", lwd = 2, xlab = expression(lambda), ylab = "Likelihood",
     main = "Likelihood for samples (a) vs (b)")
lines(lam, L_b, lwd = 2, lty = 2)
abline(v = 2, lty = 3)                        # λ = 2 from (a)
legend("topright", c("sample (a)", "sample (b)"), lwd = 2, lty = c(1, 2), bty = "n")

plot(lam, ll_a, type = "l", lwd = 2, xlab = expression(lambda), ylab = "Log-likelihood",
     main = "Log-likelihood for samples (a) vs (b)")
lines(lam, ll_b, lwd = 2, lty = 2)
abline(v = 2, lty = 3)
legend("bottomleft", c("sample (a)", "sample (b)"), lwd = 2, lty = c(1, 2), bty = "n")

## quick checks (optional)
cat("MLE (mean) for (a):", mean(x_a), "\n")   # = 2 → peak near 2, so λ=2 is reasonable
cat("MLE (mean) for (b):", mean(x_b), "\n")   # same mean, but curves sharper for (b)