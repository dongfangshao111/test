suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(rms)
  library(pROC)
  library(ranger)
  library(xgboost)
  library(shapviz)
  library(dcurves)
})

set.seed(42)

log_path <- "结果/optimized_pipeline_log.txt"
sink(log_path, split = TRUE)

cat("===== Optimized MDRO pipeline =====\n")

read_features <- function(path) {
  read_csv(path, show_col_types = FALSE) %>%
    mutate(
      gender = factor(gender),
      surg_type = factor(surg_type, levels = c("cardiac", "abdominal", "orthopedic", "other")),
      adm_category = factor(adm_category, levels = c("elective", "emergency", "other"))
    )
}

feats <- c(
  "age", "gender", "surg_type", "adm_category", "apsiii", "charlson", "htn", "diabetes",
  "wbc_max", "hemoglobin_min", "platelets_min", "albumin_min", "bun_max",
  "creatinine_max", "glucose_max", "rdw_max",
  "heart_rate_mean", "mbp_mean", "resp_rate_mean", "temperature_max", "spo2_mean",
  "vent_days", "cvc_days", "abx_n_class", "abx_broad", "abx_max_days"
)

impute_train_to_test <- function(train, test, cols) {
  for (cc in cols) {
    if (is.numeric(train[[cc]]) && any(is.na(train[[cc]]))) {
      med <- median(train[[cc]], na.rm = TRUE)
      train[[cc]][is.na(train[[cc]])] <- med
      test[[cc]][is.na(test[[cc]])] <- med
    }
  }
  list(train = train, test = test)
}

stratified_split <- function(dat, outcome = "mdro_flag", prop = 0.7) {
  set.seed(42)
  pos <- which(dat[[outcome]] == 1)
  neg <- which(dat[[outcome]] == 0)
  tr_idx <- c(sample(pos, floor(prop * length(pos))), sample(neg, floor(prop * length(neg))))
  list(train = dat[tr_idx, ], test = dat[-tr_idx, ])
}

select_lasso <- function(train, outcome = "mdro_flag") {
  x <- model.matrix(~ . - 1, data = train[feats])
  y <- train[[outcome]]
  set.seed(42)
  cv <- cv.glmnet(x, y, family = "binomial", alpha = 1, nfolds = 5)
  lv <- rownames(coef(cv, s = "lambda.1se"))[coef(cv, s = "lambda.1se")[, 1] != 0]
  lv <- setdiff(lv, "(Intercept)")
  feat_of <- function(v) {
    for (f in feats) if (v == f || startsWith(v, f)) return(f)
    v
  }
  unique(sapply(lv, feat_of))
}

auc_ci <- function(response, predictor) {
  r <- roc(response, predictor, quiet = TRUE)
  c(auc = as.numeric(auc(r)), lo = as.numeric(ci.auc(r)[1]), hi = as.numeric(ci.auc(r)[3]))
}

hl_test <- function(p, y, g = 10) {
  q <- cut(p, breaks = quantile(p, seq(0, 1, length.out = g + 1)), include.lowest = TRUE)
  obs <- tapply(y, q, sum)
  expc <- tapply(p, q, sum)
  n <- tapply(y, q, length)
  stat <- sum((obs - expc)^2 / (expc * (1 - expc / n)))
  pval <- pchisq(stat, g - 2, lower.tail = FALSE)
  c(chi2 = stat, p = pval)
}

fit_models <- function(train, test, selected) {
  glm_fit <- glm(mdro_flag ~ ., data = train[c(selected, "mdro_flag")], family = binomial)
  p_logit <- predict(glm_fit, newdata = test, type = "response")
  auc_logit <- auc_ci(test$mdro_flag, p_logit)

  x_train <- model.matrix(~ . - 1, data = train[selected])
  x_test <- model.matrix(~ . - 1, data = test[selected])
  dtrain <- xgb.DMatrix(x_train, label = train$mdro_flag)
  dtest <- xgb.DMatrix(x_test, label = test$mdro_flag)
  xgb_fit <- xgb.train(
    params = list(objective = "binary:logistic", eta = 0.05, max_depth = 3,
                  subsample = 0.8, colsample_bytree = 0.8),
    data = dtrain, nrounds = 200, verbose = 0
  )
  p_xgb <- predict(xgb_fit, dtest)
  auc_xgb <- auc_ci(test$mdro_flag, p_xgb)

  rf_fit <- ranger(
    mdro_flag ~ .,
    data = train[c(selected, "mdro_flag")],
    probability = TRUE, importance = "impurity"
  )
  p_rf <- predict(rf_fit, test[selected])$predictions[, 2]
  auc_rf <- auc_ci(test$mdro_flag, p_rf)

  list(
    glm_fit = glm_fit, xgb_fit = xgb_fit, rf_fit = rf_fit,
    p_logit = p_logit, p_xgb = p_xgb, p_rf = p_rf,
    auc_logit = auc_logit, auc_xgb = auc_xgb, auc_rf = auc_rf
  )
}

cv_auc <- function(train, selected, k = 5) {
  set.seed(42)
  folds <- sample(rep(1:k, length.out = nrow(train)))
  out <- numeric(k)
  for (i in seq_len(k)) {
    tr <- train[folds != i, ]
    va <- train[folds == i, ]
    sel <- select_lasso(tr)
    if (length(sel) == 0) sel <- c("apsiii")
    m <- glm(mdro_flag ~ ., data = tr[c(sel, "mdro_flag")], family = binomial)
    p <- predict(m, newdata = va, type = "response")
    out[i] <- as.numeric(auc(roc(va$mdro_flag, p, quiet = TRUE)))
  }
  c(mean = mean(out), sd = sd(out))
}

bootstrap_optimism <- function(train, selected, B = 200) {
  set.seed(42)
  out <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(nrow(train), replace = TRUE)
    tr <- train[idx, ]
    m <- glm(mdro_flag ~ ., data = tr[c(selected, "mdro_flag")], family = binomial)
    p_app <- predict(m, newdata = tr, type = "response")
    p_all <- predict(m, newdata = train, type = "response")
    out[b] <- as.numeric(auc(roc(tr$mdro_flag, p_app, quiet = TRUE))) -
      as.numeric(auc(roc(train$mdro_flag, p_all, quiet = TRUE)))
  }
  mean(out)
}

external_validate <- function(glm_fit, selected, ext, train) {
  for (cc in c("apsiii", "rdw_max")) {
    if (any(is.na(ext[[cc]]))) ext[[cc]][is.na(ext[[cc]])] <- median(train[[cc]], na.rm = TRUE)
  }
  lp <- predict(glm_fit, newdata = ext, type = "link")
  p <- plogis(lp)
  a <- auc_ci(ext$mdro_flag, p)
  recal <- glm(ext$mdro_flag ~ offset(lp), family = binomial)
  p_recal <- plogis(lp + coef(recal)[1])
  hl_orig <- hl_test(p, ext$mdro_flag)
  hl_recal <- hl_test(p_recal, ext$mdro_flag)
  if ("mdro_sterile_flag" %in% names(ext)) {
    a_sterile <- auc_ci(ext$mdro_sterile_flag, p)
  } else {
    a_sterile <- c(auc = NA, lo = NA, hi = NA)
  }
  list(
    auc = a, auc_sterile = a_sterile, p = p, p_recal = p_recal,
    intercept = coef(recal)[1], hl_orig = hl_orig, hl_recal = hl_recal
  )
}

make_table1 <- function(dat, path) {
  dat <- dat %>%
    mutate(
      female = if_else(gender == "F", 1L, 0L),
      elective = if_else(adm_category == "elective", 1L, 0L),
      emergency = if_else(adm_category == "emergency", 1L, 0L)
    )
  cont_vars <- c(
    "age", "apsiii", "charlson", "rdw_max", "wbc_max", "hemoglobin_min",
    "albumin_min", "bun_max", "creatinine_max", "heart_rate_mean",
    "vent_days", "cvc_days", "abx_n_class"
  )
  rows <- list()
  for (v in cont_vars) {
    vals <- split(dat[[v]], dat$mdro_flag)
    p <- tryCatch(wilcox.test(vals[["1"]], vals[["0"]])$p.value, error = function(e) NA)
    rows[[v]] <- tibble(
      variable = v,
      non_mdro = sprintf("%.1f (%.1f)", mean(vals[["0"]], na.rm = TRUE), sd(vals[["0"]], na.rm = TRUE)),
      mdro = sprintf("%.1f (%.1f)", mean(vals[["1"]], na.rm = TRUE), sd(vals[["1"]], na.rm = TRUE)),
      p = formatC(p, format = "g", digits = 3)
    )
  }
  for (v in c("female", "elective", "emergency", "htn", "diabetes")) {
    tab <- table(dat[[v]], dat$mdro_flag)
    p <- tryCatch(chisq.test(tab)$p.value, error = function(e) NA)
    n0 <- sum(tab[, 1])
    n1 <- sum(tab[, 2])
    rows[[v]] <- tibble(
      variable = v,
      non_mdro = sprintf("%d (%.1f%%)", tab[2, 1], 100 * tab[2, 1] / n0),
      mdro = sprintf("%d (%.1f%%)", tab[2, 2], 100 * tab[2, 2] / n1),
      p = formatC(p, format = "g", digits = 3)
    )
  }
  tab <- as_tibble(dat) %>%
    count(surg_type, mdro_flag) %>%
    pivot_wider(names_from = mdro_flag, values_from = n, names_prefix = "mdro_") %>%
    mutate(
      variable = "surg_type",
      non_mdro = sprintf("%d (%.1f%%)", mdro_0, 100 * mdro_0 / sum(mdro_0)),
      mdro = sprintf("%d (%.1f%%)", mdro_1, 100 * mdro_1 / sum(mdro_1)),
      p = formatC(chisq.test(table(dat$surg_type, dat$mdro_flag))$p.value, format = "g", digits = 3)
    ) %>%
    select(variable, non_mdro, mdro, p)
  out <- bind_rows(c(rows, list(tab)))
  write_csv(out, path)
  out
}

dat48 <- read_features("结果/mdro_features_landmark_48.csv")
ext48 <- read_csv("结果/mdro_external_mimiciii_landmark_48.csv", show_col_types = FALSE) %>%
  mutate(
    gender = factor(gender),
    surg_type = factor(surg_type, levels = c("cardiac", "abdominal", "orthopedic", "other")),
    adm_category = factor(adm_category, levels = c("elective", "emergency", "other"))
  )

cat("\n===== 48h optimized development cohort =====\n")
cat("Rows:", nrow(dat48), "MDRO:", sum(dat48$mdro_flag), "\n")

table1 <- make_table1(dat48, "结果/table1_optimized.csv")
cat("\nTable 1 saved.\n")

split48 <- stratified_split(dat48)
imp48 <- impute_train_to_test(split48$train, split48$test, feats)
train48 <- imp48$train
test48 <- imp48$test

sel48 <- select_lasso(train48)
cat("LASSO selected:", paste(sel48, collapse = ", "), "\n")

models48 <- fit_models(train48, test48, sel48)
cat("Logistic AUC:", models48$auc_logit, "\n")
cat("XGBoost AUC:", models48$auc_xgb, "\n")
cat("RF AUC:", models48$auc_rf, "\n")

cv48 <- cv_auc(train48, sel48)
cat("5-fold CV AUC:", cv48, "\n")
opt48 <- bootstrap_optimism(train48, sel48, B = 200)
cat("Bootstrap optimism:", opt48, "\n")

ext48_imp <- ext48
for (cc in c("apsiii", "rdw_max")) {
  if (any(is.na(ext48_imp[[cc]]))) ext48_imp[[cc]][is.na(ext48_imp[[cc]])] <- median(train48[[cc]], na.rm = TRUE)
}
ext48_res <- external_validate(models48$glm_fit, sel48, ext48_imp, train48)
cat("External AUC:", ext48_res$auc, "\n")
cat("External sterile AUC:", ext48_res$auc_sterile, "\n")
cat("External HL orig:", ext48_res$hl_orig, "\n")
cat("External HL recal:", ext48_res$hl_recal, "\n")

# ---- 内部无菌部位：AUC、OR、LASSO ----
cat("\n===== Internal sterile-site sensitivity =====\n")
sterile48 <- read_csv("结果/mdro_sterile_landmark_48.csv", show_col_types = FALSE)
dat48s <- dat48 %>%
  left_join(sterile48, by = "stay_id") %>%
  mutate(mdro_sterile_flag = if_else(is.na(mdro_sterile_flag), 0L, mdro_sterile_flag))
split_s <- stratified_split(dat48s)
imp_s <- impute_train_to_test(split_s$train, split_s$test, feats)
train_s <- imp_s$train; test_s <- imp_s$test
m_sterile <- glm(mdro_sterile_flag ~ surg_type + apsiii + rdw_max, data = train_s, family = binomial)
p_sterile <- predict(m_sterile, newdata = test_s, type = "response")
cat("Internal sterile AUC:", auc_ci(test_s$mdro_sterile_flag, p_sterile), "\n")
ci_or <- exp(confint(m_sterile)["surg_typeabdominal", ])
cat("Sterile abdominal OR:", round(exp(coef(m_sterile)["surg_typeabdominal"]), 3),
    " 95%CI:", round(ci_or[1], 3), "-", round(ci_or[2], 3), "\n")
sel_sterile <- select_lasso(train_s, outcome = "mdro_sterile_flag")
cat("Sterile LASSO (", length(sel_sterile), "):", paste(sel_sterile, collapse = ", "), "\n")

dat24 <- read_features("结果/mdro_features_landmark_24.csv")
dat72 <- read_features("结果/mdro_features_landmark_72.csv")
run_landmark <- function(dat, label) {
  sp <- stratified_split(dat)
  imp <- impute_train_to_test(sp$train, sp$test, feats)
  tr <- imp$train
  te <- imp$test
  sel <- select_lasso(tr)
  mod <- fit_models(tr, te, sel)
  cat(sprintf("%s: n=%d MDRO=%d LASSO=%d Logistic AUC=%.3f\n",
              label, nrow(dat), sum(dat$mdro_flag), length(sel), mod$auc_logit[1]))
  cat("   selected:", paste(sel, collapse = ", "), "\n")
  list(sel = sel, auc = mod$auc_logit[1])
}

cat("\n===== Landmark sensitivity =====\n")
lm24 <- run_landmark(dat24, "24h")
lm48 <- run_landmark(dat48, "48h")
lm72 <- run_landmark(dat72, "72h")

png("结果/fig_roc.png", width = 1800, height = 1800, res = 300)
roc1 <- roc(test48$mdro_flag, models48$p_logit, quiet = TRUE)
roc2 <- roc(test48$mdro_flag, models48$p_xgb, quiet = TRUE)
roc3 <- roc(test48$mdro_flag, models48$p_rf, quiet = TRUE)
plot(roc1, col = "#1f77b4", lwd = 2, legacy.axes = TRUE, main = "Optimized ROC")
lines(roc2, col = "#d62728", lwd = 2)
lines(roc3, col = "#2ca02c", lwd = 2)
legend("bottomright", legend = c(
  sprintf("Logistic AUC=%.3f", auc(roc1)),
  sprintf("XGBoost AUC=%.3f", auc(roc2)),
  sprintf("RF AUC=%.3f", auc(roc3))
), col = c("#1f77b4", "#d62728", "#2ca02c"), lwd = 2, bty = "n")
dev.off()

dd <<- datadist(train48[sel48])
options(datadist = "dd")
lrm_fit48 <- lrm(as.formula(paste("mdro_flag ~", paste(sel48, collapse = " + "))),
                 data = train48, x = TRUE, y = TRUE)
png("结果/fig_nomogram.png", width = 2600, height = 1800, res = 300)
nom <- nomogram(lrm_fit48, fun = plogis, funlabel = "Risk of MDRO",
                fun.at = c(0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5))
plot(nom)
dev.off()

x_sel_test <- model.matrix(~ . - 1, data = test48[sel48])
shp <- shapviz(models48$xgb_fit, X_pred = x_sel_test)
png("结果/fig_shap.png", width = 2200, height = 1600, res = 300)
sv_importance(shp, kind = "bee", show_numbers = TRUE)
dev.off()

cal <- calibrate(lrm_fit48, method = "boot", B = 200)
png("结果/fig_calibration.png", width = 1800, height = 1800, res = 300)
plot(cal, xlab = "Predicted Probability", ylab = "Observed Probability",
     main = "Optimized calibration")
abline(0, 1, col = "grey70", lty = 2)
dev.off()

test48$pred <- models48$p_logit
dca_obj <- dca(mdro_flag ~ pred, data = test48)
png("结果/fig_dca.png", width = 1800, height = 1600, res = 300)
plot(dca_obj, smooth = FALSE)
dev.off()

cat("\nFigures saved.\n")
cat("\n===== Done =====\n")
sink()
