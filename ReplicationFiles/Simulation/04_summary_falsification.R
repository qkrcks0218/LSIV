raw <- read.csv("Merge_Fal_F.csv")

## Translate scenario names in results from the original three designs.
if (!"omega" %in% names(raw)) {
  scenario <- if ("dgp" %in% names(raw)) raw$dgp else raw$scenario
  if (is.null(scenario)) {
    stop("Input must contain an omega, dgp, or scenario column.", call. = FALSE)
  }
  legacy_omega <- c(lsiv = 0, mild = 3, severe = 4.5)
  raw$omega <- unname(legacy_omega[tolower(scenario)])
}
if (!is.numeric(raw$omega) || any(!is.finite(raw$omega) | raw$omega < 0)) {
  stop("Violation coefficients must be finite nonnegative numbers.", call. = FALSE)
}

N_VALUES <- sort(unique(raw$n))
OMEGA_VALUES <- sort(unique(raw$omega))

## Missing diagnostic columns summarize as NA.
col <- function(g, name) if (is.null(g[[name]])) rep(NA_real_, nrow(g)) else g[[name]]
finite_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}
finite_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) min(x) else NA_real_
}

summarize_group <- function(g) {
  ok <- !is.na(g$reject)
  k <- sum(g$reject[ok]); m <- sum(ok)
  p <- if (m) k / m else NA_real_
  mcse <- if (m) sqrt(p * (1 - p) / m) else NA_real_
  p_value <- col(g, "p_value")
  statistic <- col(g, "statistic")
  critical_value <- col(g, "critical_value")
  marginal_first_stage <- col(g, "marginal_first_stage")
  reversal_probability <- col(g, "reversal_probability")
  converged <- col(g, "converged")
  ## A Wilson interval remains informative when there are zero rejections.
  z <- stats::qnorm(0.975)
  center <- if (m) (p + z^2 / (2 * m)) / (1 + z^2 / m) else NA_real_
  half <- if (m) z * sqrt(p * (1 - p) / m + z^2 / (4 * m^2)) /
    (1 + z^2 / m) else NA_real_
  data.frame(
    omega = g$omega[1L],
    n = g$n[1L], reps = nrow(g), n_ok = m, n_failed = sum(!ok),
    rejections = k, rejection_probability = p, mcse = mcse,
    wilson_lower = max(0, center - half), wilson_upper = min(1, center + half),
    mean_p_value = finite_mean(p_value[ok]),
    mean_statistic = finite_mean(statistic[ok]),
    mean_critical_value = finite_mean(critical_value[ok]),
    mean_marginal_first_stage = finite_mean(marginal_first_stage[ok]),
    mean_reversal_probability = finite_mean(reversal_probability[ok]),
    ## With Super Learner nuisances the fit can fail to converge or hit the
    ## Assumption (A3)/(A5) diagnostics, so a rejection probability is only
    ## interpretable alongside these.
    n_converged = if (all(is.na(converged[ok]))) NA_integer_ else
      sum(converged[ok] == 1, na.rm = TRUE),
    mean_att = finite_mean(col(g, "att")[ok]),
    mean_g_floor_frac = finite_mean(col(g, "g_floor_frac")[ok]),
    min_relevance = finite_min(col(g, "min_relevance")[ok]),
    mean_seconds = finite_mean(col(g, "seconds")), stringsAsFactors = FALSE)
}

groups <- split(raw, interaction(raw$omega, raw$n, drop = TRUE))
summary <- do.call(rbind, lapply(groups, summarize_group))
summary <- summary[order(summary$omega, summary$n), ]
rownames(summary) <- NULL

colors <- c(rgb(0,0,0,0.4),
            rgb(0,0,0,0.8),
            rgb(1,0,0,0.4),
            rgb(1,0,0,0.8),
            rgb(0,0,1,0.4),
            rgb(0,0,1,0.8))
shapes <- rep(c(16L, 17L, 15L, 18L, 3L, 4L), 
              length.out = length(OMEGA_VALUES))
cexs <- c(1.5,1,1,1.5,1,1)
labels <- c(
  expression(upsilon == 0 ~ "(LSIV and" ~ H[0] ~ "hold)"),
  expression(upsilon == 1 ~ "(" * H[0] ~ "holds)"),
  expression(upsilon == 2),
  expression(upsilon == 3),
  expression(upsilon == 4),
  expression(upsilon == 5)
)

png("Falsification.png",height=5,width=10,unit="in",res=500)
par(mar=c(3.5,3.5,2,0.5))
draw_power_curve <- function() {
  graphics::plot(c(0,4000), c(-0.05, 1.05), 
                 type = "n",
                 xlab = "", 
                 ylab = "",
                 xaxt = "n",
                 yaxs = "i",
                 main = "" )
  axis(1,at=(1:8)*500) 
  
  title(main="Falsification Test")
  title(xlab="Sample size N", ylab="Rejection probability",line=2.5)
  graphics::abline(h = 0.05, lty = 2, col = "gray40")
  for (j in seq_along(OMEGA_VALUES)) {
    z <- summary[summary$omega == OMEGA_VALUES[j], ]
    # graphics::segments(z$n, z$wilson_lower, z$n, z$wilson_upper,
    #                    col = colors[j])
    graphics::lines(z$n, z$rejection_probability, 
                    type = "b", 
                    lwd = 2,
                    pch = shapes[j], 
                    col = colors[j],
                    cex = cexs[j])
  }
  graphics::legend("topleft", legend = labels,
                   col = colors, pch = shapes, pt.cex=cexs,
                   lty = 1, lwd = 2, bty = "n")
  text(-200,0.08,"Nominal 0.05",pos=4)
}
draw_power_curve()
dev.off()
