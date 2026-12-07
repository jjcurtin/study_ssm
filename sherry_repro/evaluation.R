#This file is to evaluate the model performance on 3 different windows
#could run on both mle results and map results
#when evaluation, we keep the fixed 130 participants on all 3 windows,
#which is day 8-35, day 36-63, day 64-79.

library(tidyverse)
library(tidymodels)

# Load prediction results
pred_out <- read_csv("S:/ssm_capstone/chtc/batch1/output/batch_results.csv")

# Create three new windows
pred_window <- pred_out |>
  mutate(
    window = case_when(
      between(day, 8, 35)  ~ 1L,
      between(day, 36, 63) ~ 2L,
      between(day, 64, 79) ~ 3L,
      TRUE ~ NA_integer_
    )
  ) |>
  filter(!is.na(window))

# Count prediction days per participant per window
participant_window <- pred_window |>
  group_by(subid, window) |>
  summarise(
    n_days = n_distinct(day),
    .groups = "drop"
  )

# Check window completeness
window_completeness <- participant_window |>
  mutate(
    expected_days = case_when(
      window %in% c(1, 2) ~ 28L,
      window == 3 ~ 16L
    )
  ) |>
  group_by(window) |>
  summarise(
    n_participants = n(),
    n_complete = sum(n_days == expected_days),
    n_incomplete = sum(n_days < expected_days),
    .groups = "drop"
  )

window_completeness

# Identify participants with all 3 complete windows
fixed_cohort <- participant_window |>
  mutate(
    expected_days = case_when(
      window %in% c(1, 2) ~ 28L,
      window == 3 ~ 16L
    )
  ) |>
  filter(n_days == expected_days) |>
  group_by(subid) |>
  summarise(
    n_complete_windows = n_distinct(window),
    .groups = "drop"
  ) |>
  filter(n_complete_windows == 3)

nrow(fixed_cohort)

# Select predictions from the fixed cohort
pred_fixed <- pred_window |>
  semi_join(fixed_cohort, by = "subid")

# Check the fixed cohort
pred_fixed |>
  group_by(window) |>
  summarise(
    n_participants = n_distinct(subid),
    n_predictions = n(),
    .groups = "drop"
  )

# Prepare predictions for evaluation
pred_fixed_eval <- pred_fixed |>
  filter(!is.na(actual), is.finite(pred)) |>
  mutate(
    truth = factor(
      actual,
      levels = c(0, 1),
      labels = c("no_lapse", "lapse")
    ),
    prob = pmax(0, pmin(1, pred)),
    prob_safe = pmax(1e-15, pmin(1 - 1e-15, prob))
  )

# Check observations and lapse distribution
pred_fixed_eval |>
  group_by(window) |>
  summarise(
    n_participants = n_distinct(subid),
    n_predictions = n(),
    n_lapse = sum(actual == 1),
    lapse_rate = mean(actual == 1),
    .groups = "drop"
  )

# AUROC by window
auc_fixed <- pred_fixed_eval |>
  group_by(window) |>
  roc_auc(
    truth = truth,
    prob,
    event_level = "second"
  )

auc_fixed

# Log Loss by window
logloss_fixed <- pred_fixed_eval |>
  group_by(window) |>
  mn_log_loss(
    truth = truth,
    prob_safe,
    event_level = "second"
  )

logloss_fixed

pred_fixed_eval |>
  group_by(window) |>
  summarise(
    mean_pred = mean(prob),
    mean_actual = mean(actual),
    min_pred = min(pred),
    max_pred = max(pred),
    .groups = "drop"
  )


