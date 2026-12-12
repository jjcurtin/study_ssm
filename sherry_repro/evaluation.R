# This file is to evaluate the model performance on 3 different windows
# run on both mle results and map results
# when evaluation, we keep the fixed 118 participants on all 3 windows,
# which is day 8-35, day 36-63, day 64-79.
# And bayesian comparison between model with and without prior, 
# and between 3 windows(early middle late)
suppressPackageStartupMessages({
  library(tidyverse)
  library(tidymodels)
  library(tidyposterior)
})

# Load prediction results
pred_out <- read_csv("S:/ssm_capstone/chtc/batch1/output/batch_results.csv")
map_out <- read.csv("S:/ssm_capstone/chtc/batch2/output/batch_results_118.csv")

# Extract participant IDs from the first MAP submission
map_subids <- unique(map_out$subid)

# Keep the same participants in MLE results
mle_out <- pred_out |>
  filter(subid %in% map_subids)

# Define evaluation windows
create_windows <- function(data) {
  data |>
    mutate(
      window = case_when(
        between(day, 8, 35)  ~ 1L,
        between(day, 36, 63) ~ 2L,
        between(day, 64, 79) ~ 3L,
        TRUE ~ NA_integer_
      )
    ) |>
    filter(!is.na(window))
}

mle_window <- create_windows(mle_out)

map_window <- create_windows(map_out)

# check window completeness and lapse rate per window
bind_rows(
  mle_window |> mutate(model = "MLE"),
  map_window |> mutate(model = "MAP")
) |>
  group_by(model, window) |>
  summarise(
    n_participants = n_distinct(subid),
    n_predictions = n(),
    n_lapse = sum(actual == 1),
    lapse_rate = mean(actual == 1),
    .groups = "drop"
  )

# Combine MLE and MAP results
pred_compare <- bind_rows(
  mle_window |> mutate(model = "MLE"),
  map_window |> mutate(model = "MAP")
)

# Prepare predictions for evaluation
pred_compare_eval <- pred_compare |>
  mutate(
    truth = factor(
      actual,
      levels = c(0, 1),
      labels = c("no_lapse", "lapse")
    ),
    prob = pmax(0, pmin(1, pred)),
    prob_safe = pmax(1e-15, pmin(1 - 1e-15, prob))
  )


# AUROC by model and window
auc_compare <- pred_compare_eval |>
  group_by(model, window) |>
  roc_auc(
    truth = truth,
    prob,
    event_level = "second"
  )

auc_compare

# Log loss by model and window
logloss_compare <- pred_compare_eval |>
  group_by(model, window) |>
  mn_log_loss(
    truth = truth,
    prob_safe,
    event_level = "second"
  )

logloss_compare

# Combine evaluation metrics
metrics_compare <- bind_rows(
  auc_compare,
  logloss_compare
) |>
  select(model, window, .metric, .estimate) |>
  pivot_wider(
    names_from = .metric,
    values_from = .estimate
  ) |>
  arrange(window, model)

metrics_compare

# Overall AUROC
auc_overall <- pred_compare_eval |>
  group_by(model) |>
  roc_auc(
    truth = truth,
    prob,
    event_level = "second"
  )

# Overall log loss
logloss_overall <- pred_compare_eval |>
  group_by(model) |>
  mn_log_loss(
    truth = truth,
    prob_safe,
    event_level = "second"
  )

# Combine overall metrics
metrics_overall <- bind_rows(
  auc_overall,
  logloss_overall
) |>
  select(model, .metric, .estimate) |>
  pivot_wider(
    names_from = .metric,
    values_from = .estimate
  )

metrics_overall

# Calculate participant-level log loss
participant_logloss <- pred_compare_eval |>
  group_by(subid, model, window) |>
  mn_log_loss(
    truth = truth,
    prob_safe,
    event_level = "second"
  )

participant_logloss

# Prepare performance statistics for Bayesian analysis
test_metrics <- participant_logloss |>
  select(subid, model, window, .estimate) |>
  mutate(
    condition = str_c(model, window, sep = "_")
  ) |>
  select(
    id = subid,
    condition,
    statistic = .estimate
  ) |>
  pivot_wider(
    names_from = condition,
    values_from = statistic
  )

test_metrics

set.seed(101)

pp_logloss <- test_metrics |>
  perf_mod(
    formula = statistic ~ model + (1 | id),
    transform = tidyposterior::no_trans,
    iter = 6000,
    chains = 4,
    adapt_delta = .99,
    family = gaussian,
    hetero_var = FALSE
  )

pp_logloss_tidy <- pp_logloss |>
  tidy(seed = 123)

pp_logloss_perf <- pp_logloss_tidy |>
  group_by(model) |>
  summarise(
    pp_median = quantile(posterior, probs = .5),
    pp_lower = quantile(posterior, probs = .025),
    pp_upper = quantile(posterior, probs = .975)
  )

pp_logloss_perf

# Compare MLE and MAP within each window
ci_prior <- pp_logloss |>
  contrast_models(
    list_1 = c("MLE_1", "MLE_2", "MLE_3"),
    list_2 = c("MAP_1", "MAP_2", "MAP_3"),
    seed = 123
  ) |>
  summary(prob = 0.95, size = 0)

ci_prior

# Compare adjacent time windows within each model
ci_window <- pp_logloss |>
  contrast_models(
    list_1 = c(
      "MLE_1", "MLE_2",
      "MAP_1", "MAP_2"
    ),
    list_2 = c(
      "MLE_2", "MLE_3",
      "MAP_2", "MAP_3"
    ),
    seed = 123
  ) |>
  summary(prob = 0.95, size = 0)

ci_window

# Save the fitted Bayesian model
saveRDS(pp_logloss, "sherry_repro/bayesian/pp_logloss.rds")

# Save posterior summaries of model performance
write.csv(pp_logloss_perf, "sherry_repro/bayesian/posterior_logloss.csv",
          row.names = FALSE)

# Save comparisons between MLE and MAP
write.csv(ci_prior, "sherry_repro/bayesian/bayesian_prior_comparison.csv",
          row.names = FALSE)

# Save comparisons across time windows
write.csv(ci_window, "sherry_repro/bayesian/bayesian_window_comparison.csv",
          row.names = FALSE)
