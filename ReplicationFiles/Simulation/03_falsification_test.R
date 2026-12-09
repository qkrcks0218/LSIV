args <- (commandArgs(trailingOnly=TRUE))
if(length(args) == 1){
  BATCH <- as.numeric(args[1])  #folder number
  set.seed(BATCH)
} else {
  stop()
}

library(LSIV)
source("00_common.R")

NUM_BOOT <- 1000L
SL_LIST <- 1:9
NUM_CROSSFIT <- 3L
NUM_FOLDS <- 2L
LEVEL <- 0.95
Y_BINS <- 20L
X_BINS <- 5L
N_GRID <- 101L
BW_QUANTILE <- c(0.5,0.75,0.9,0.95)

OMEGA_VALUES <- 0:5

HYPERPARAMETER <- expand.grid(
  n = seq.int(500L, 4000L, by = 500L),
  omega = OMEGA_VALUES,
  type = "continuous",
  seed = 1:500,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

BATCH <- as.integer(BATCH)

N <- HYPERPARAMETER$n[BATCH]
OMEGA <- HYPERPARAMETER$omega[BATCH]
TYPE <- HYPERPARAMETER$type[BATCH]
SEED <- HYPERPARAMETER$seed[BATCH]

message(sprintf(
  "BATCH=%d/%d: N=%d, omega=%d, type=%s, seed=%d",
  BATCH, nrow(HYPERPARAMETER), N, OMEGA, TYPE, SEED
))

## Each LSIV call runs one cross-fit so that a failed fit does not interrupt
## the other repeats on the same simulated dataset.
one_rep <- function(seed, n, omega, type) {
  data_seed <- as.integer(seed)
  bootstrap_seed <- data_seed + 500000000L
  warnings <- character(0)
  split_errors <- rep("", NUM_CROSSFIT)
  p_values <- rep(NA_real_, NUM_CROSSFIT)
  started <- proc.time()[[3L]]

  ans <- withCallingHandlers(
    tryCatch({
      set.seed(data_seed)
      d <- lsiv_dgp(n, type = type, omega = omega)

      ## Keep the original estimation RNG stream across cross-fits.
      set.seed(bootstrap_seed)
      splits <- lapply(seq_len(NUM_CROSSFIT), function(s) {
        tryCatch({
          fit <- LSIV::LSIV(
            d$Y, d$A, d$Z, d$X,
            y_type = type,
            Overall.Estimation_SL.list = SL_LIST,
            Overall.Estimation_num.crossfit = 1L,
            Overall.Estimation_num.fold = NUM_FOLDS,
            y_num.grid = N_GRID,
            outcome_include.observed = FALSE,
            outcome_density = "np_gss_cv",
            ratio_bandwidth = "cv_common",
            ratio_bandwidth.cv.grid = BW_QUANTILE,
            falsification = TRUE,
            falsification_num.boot = NUM_BOOT,
            falsification_num.bin = c(Y_BINS, rep.int(X_BINS, ncol(d$X))),
            falsification_floor = NULL,
            falsification_categorical = NULL,
            level = LEVEL
          )
          nuisance <- fit$nuisance
          first_stage <- nuisance$pA1_z1 - nuisance$pA1_z0
          list(
            ft = fit$falsification[c("p_value", "statistic", "critical_value",
                                     "n_dictionary")],
            att = unname(stats::coef(fit)["ATT"]),
            converged = isTRUE(fit$converged),
            g_floor_frac = unname(fit$diagnostics[["g_floor_frac"]]),
            min_relevance = unname(fit$diagnostics[["min_relevance"]]),
            first_stage_min = min(first_stage),
            first_stage_mean = mean(first_stage)
          )
        }, error = function(e) {
          split_errors[s] <<- conditionMessage(e)
          message(sprintf("Cross-fit %d failed: %s", s, split_errors[s]))
          NULL
        })
      })

      p_values <- vapply(splits, function(split) {
        split$ft$p_value %||% NA_real_
      }, numeric(1L))
      valid <- which(is.finite(p_values))
      if (!length(valid)) {
        stop("No cross-fit returned a finite falsification p-value.",
             call. = FALSE)
      }

      p_value <- stats::median(p_values[valid])
      representative <- valid[which.min(abs(p_values[valid] - p_value))]
      ft <- splits[[representative]]$ft
      ft$p_value <- p_value
      ft$reject <- p_value <= 1 - LEVEL

      completed <- Filter(Negate(is.null), splits)
      last <- completed[[length(completed)]]
      att <- vapply(completed, `[[`, numeric(1L), "att")
      list(
        ft = ft,
        representative_crossfit = representative,
        att = stats::median(att[is.finite(att)]),
        converged = all(vapply(completed, `[[`, logical(1L), "converged")),
        g_floor_frac = stats::median(
          vapply(completed, `[[`, numeric(1L), "g_floor_frac")
        ),
        min_relevance = stats::median(
          vapply(completed, `[[`, numeric(1L), "min_relevance")
        ),
        marginal_first_stage = mean(d$pA1 - d$pA0),
        reversal_probability = mean(d$pA1 < d$pA0),
        reversal_magnitude = mean(pmax(d$pA0 - d$pA1, 0)),
        last_crossfit_min_conditional_first_stage = last$first_stage_min,
        last_crossfit_mean_conditional_first_stage = last$first_stage_mean
      )
    }, error = function(e) {
      structure(conditionMessage(e), class = "lsiv_falsification_error")
    }),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seconds <- proc.time()[[3L]] - started
  
  split_p_values <- paste(signif(p_values, 8L), collapse = ";")
  failed <- which(nzchar(split_errors))
  error_messages <- sprintf("Cross-fit %d: %s", failed, split_errors[failed])

  prefix <- data.frame(
    omega = omega,
    n = n,
    type = type,
    seed = seed,
    data_seed = data_seed,
    bootstrap_seed = bootstrap_seed,
    num_crossfit = NUM_CROSSFIT,
    num_fold = NUM_FOLDS,
    stringsAsFactors = FALSE
  )
  if (inherits(ans, "lsiv_falsification_error")) {
    return(cbind(
      prefix,
      data.frame(
        reject = NA, p_value = NA_real_, statistic = NA_real_,
        critical_value = NA_real_, dictionary_size = NA_integer_,
        split_p_values = split_p_values, representative_crossfit = NA_integer_,
        att = NA_real_, converged = NA, g_floor_frac = NA_real_,
        min_relevance = NA_real_,
        marginal_first_stage = NA_real_, reversal_probability = NA_real_,
        reversal_magnitude = NA_real_,
        last_crossfit_min_conditional_first_stage = NA_real_,
        last_crossfit_mean_conditional_first_stage = NA_real_,
        seconds = unname(seconds),
        n_warnings = length(warnings),
        warning = paste(unique(warnings), collapse = " | "),
        error = paste(c(as.character(ans), error_messages), collapse = " | "),
        stringsAsFactors = FALSE
      )
    ))
  }
  
  cbind(
    prefix,
    data.frame(
      reject = ans$ft$reject,
      p_value = ans$ft$p_value,
      statistic = ans$ft$statistic,
      critical_value = ans$ft$critical_value,
      dictionary_size = ans$ft$n_dictionary,
      split_p_values = split_p_values,
      representative_crossfit = ans$representative_crossfit,
      att = ans$att,
      converged = ans$converged,
      g_floor_frac = ans$g_floor_frac,
      min_relevance = ans$min_relevance,
      marginal_first_stage = ans$marginal_first_stage,
      reversal_probability = ans$reversal_probability,
      reversal_magnitude = ans$reversal_magnitude,
      last_crossfit_min_conditional_first_stage =
        ans$last_crossfit_min_conditional_first_stage,
      last_crossfit_mean_conditional_first_stage =
        ans$last_crossfit_mean_conditional_first_stage,
      seconds = unname(seconds),
      n_warnings = length(warnings),
      warning = paste(unique(warnings), collapse = " | "),
      error = paste(error_messages, collapse = " | "), stringsAsFactors = FALSE
    )
  )
}

## ---------------------------------------------------------------------------
## Run this batch's single cell and write it out, exactly as
## 01_compare_methods.R does: one CSV per job, merged afterwards.
## ---------------------------------------------------------------------------

row <- one_rep(
  seed = SEED,
  n = N,
  omega = OMEGA,
  type = TYPE
)

output_columns <- c("omega", "n", "type", "seed", "reject")

write.csv(
  row[, output_columns, drop = FALSE],
  sprintf("Falsification_N%04d_omega%d_B%05d.csv", N, OMEGA, SEED),
  row.names = FALSE
)
