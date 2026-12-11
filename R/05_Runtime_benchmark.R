
library(arrow)
library(dplyr)
library(rrobot)
library(cellWise)
library(microbenchmark)

n_sims <- as.integer(Sys.getenv("N_SIMS", "2"))

dir.create("benchmark-results", showWarnings = FALSE)

# Match the paper's simulation settings
df <- open_dataset("data/rawdata_simulations.parquet") |>
  filter(
    simulation <= n_sims,
    threshold == 0.6,
    percentage %in% c("1%", "5%", "10%", "20%")
  ) |>
  select(simulation, distribution, percentage,
         outlier_infused_values) |>
  collect()

datasets <- df |>
  group_by(simulation, distribution, percentage) |>
  group_split()

stopifnot(length(datasets) == n_sims * 6 * 4)
stopifnot(all(vapply(datasets, nrow, integer(1)) == 500))

# SHASH with settings used in the paper
shash_fit <- function(x, tail, init) {
  rrobot::SHASH_out(
    x,
    thr0 = 2.58,
    thr1 = 3,
    thr = 3,
    tail = tail,
    method_init = init,
    thr_iso = 0.6,
    iso_seed = 1,
    maxit = 100,
    max_abs_z = 20,
    min_frac = 0.01
  )
}

# Six methods
methods <- list(
  "Robust Z-scoring" = function(x, tail) {
    rrobot:::emprule_rob(x, thr = 3, tail = tail)
  },
  
  "RewML Box-Cox/YJ" = function(x, tail) {
    z <- as.vector(cellWise::transfo(
      x, type = "bestObj",
      robust = TRUE, standardize = TRUE
    )$Y)
    
    if (tail == "both") abs(z) > 3 else z > 3
  },
  
  "iForest+" = function(x, tail) {
    !rrobot::outlier_init(
      x, method = "isoplus",
      thr_iso = 0.6, tail = tail, seed = 1
    )$weight_new
  },
  
  "SHASH-z" = function(x, tail) {
    shash_fit(x, tail, "emprule")
  },
  
  "SHASH-i" = function(x, tail) {
    shash_fit(x, tail, "isoplus")
  },
  
  "SHASH-50" = function(x, tail) {
    shash_fit(x, tail, "fifty")
  }
)

get_tail <- function(dist) {
  if (dist %in% c("df_normal", "df_T", "df_laplace")) {
    "both"
  } else {
    "upper"
  }
}

# Warm up all methods before timing
first <- datasets[[1]]

for (f in methods) {
  invisible(try(
    suppressWarnings(f(
      first$outlier_infused_values,
      get_tail(first$distribution[1])
    )),
    silent = TRUE
  ))
}

# Randomize method order within each dataset
set.seed(42)

orders <- lapply(datasets, function(d) {
  sample(names(methods))
})

results <- list()
k <- 0L

for (j in seq_along(datasets)) {
  
  d <- datasets[[j]]
  x <- d$outlier_infused_values
  tail <- get_tail(d$distribution[1])
  
  for (method in orders[[j]]) {
    
    f <- methods[[method]]
    error_msg <- NA_character_
    warning_msg <- character()
    result <- NULL
    
    elapsed_ms <- tryCatch(
      withCallingHandlers({
        
        timing <- microbenchmark(
          result <- f(x, tail),
          times = 1L
        )
        
        as.numeric(timing$time) / 1e6
        
      }, warning = function(w) {
        warning_msg <<- c(
          warning_msg, conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }),
      error = function(e) {
        error_msg <<- conditionMessage(e)
        NA_real_
      }
    )
    
    k <- k + 1L
    
    results[[k]] <- data.frame(
      simulation = d$simulation[1],
      distribution = d$distribution[1],
      contamination = d$percentage[1],
      method = method,
      runtime_ms = elapsed_ms,
      failed = !is.na(error_msg),
      degenerate = if (startsWith(method, "SHASH") &&
                       is.list(result)) {
        result$degenerate
      } else {
        NA
      },
      converged = if (startsWith(method, "SHASH") &&
                      is.list(result)) {
        result$converged
      } else {
        NA
      },
      error = error_msg,
      warning = paste(warning_msg, collapse = " | ")
    )
    
  }
  
  if (j %% 10 == 0) {
    message("Completed ", j, " / ", length(datasets))
  }
}

runtime <- bind_rows(results)

# Save individual measurements
write.csv(
  runtime,
  "benchmark-results/runtime_raw.csv",
  row.names = FALSE
)

# Overall summary
summary <- runtime |>
  group_by(method) |>
  summarise(
    n_attempted = n(),
    n_failed = sum(failed),
    n_degenerate = sum(degenerate %in% TRUE),
    median_ms = median(runtime_ms, na.rm = TRUE),
    Q1_ms = quantile(runtime_ms, 0.25, na.rm = TRUE),
    Q3_ms = quantile(runtime_ms, 0.75, na.rm = TRUE),
    IQR_ms = IQR(runtime_ms, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  summary,
  "benchmark-results/runtime_summary.csv",
  row.names = FALSE
)

# Summary by distribution and contamination
scenario_summary <- runtime |>
  group_by(method, distribution, contamination) |>
  summarise(
    n_attempted = n(),
    n_failed = sum(failed),
    median_ms = median(runtime_ms, na.rm = TRUE),
    IQR_ms = IQR(runtime_ms, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  scenario_summary,
  "benchmark-results/runtime_by_scenario.csv",
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = "benchmark-results/sessionInfo.txt"
)

print(summary)
