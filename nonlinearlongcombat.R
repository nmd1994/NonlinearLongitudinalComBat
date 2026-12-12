
nlongcombat = function(features, knot, ranef, X_nlin,
                       X_lin = NULL, batch) {

  # -----------------------------------------
  # 1. Prepare data
  # -----------------------------------------

  features = as.matrix(features)

  n = nrow(features)
  p = ncol(features)

  if (is.null(X_nlin)) {
    X_nlin = matrix(numeric(0), nrow = n, ncol = 0)
  } else {
    X_nlin = as.matrix(X_nlin)
  }

  if (is.null(X_lin)) {
    X_lin = matrix(numeric(0), nrow = n, ncol = 0)
  } else {
    X_lin = as.matrix(X_lin)
  }

  batch = droplevels(as.factor(batch))
  subid = droplevels(as.factor(ranef))

  # Check dimensions

  if (length(batch) != n ||
      length(subid) != n ||
      nrow(X_nlin) != n ||
      nrow(X_lin) != n) {
    stop("Dimensions of features, predictors, batch and ranef do not match.")
  }

  if (nlevels(batch) < 2) {
    stop("At least two batches are required.")
  }

  if (anyNA(features) || anyNA(X_nlin) ||
      anyNA(X_lin) || anyNA(batch) || anyNA(subid)) {
    stop("Missing values are not allowed.")
  }

  if (any(!is.finite(features)) ||
      any(!is.finite(X_nlin)) ||
      any(!is.finite(X_lin))) {
    stop("Features and predictors must contain finite values.")
  }

  if (length(knot) != 1 || !is.finite(knot) ||
      knot < 3) {
    stop("knot must be a single finite value of at least 3.")
  }

  # Assign predictor names if necessary

  if (ncol(X_nlin) > 0 && is.null(colnames(X_nlin))) {
    colnames(X_nlin) = paste0("nonlinear", seq_len(ncol(X_nlin)))
  }

  if (ncol(X_lin) > 0 && is.null(colnames(X_lin))) {
    colnames(X_lin) = paste0("linear", seq_len(ncol(X_lin)))
  }

  # -----------------------------------------
  # 2. Initialize matrices
  # -----------------------------------------

  stand = numeric(p)

  maxi = matrix(0, n, p)
  Fitted_site = matrix(0, n, p)
  Residual = matrix(0, n, p)
  eta_full = matrix(0, n, p)

  colnames(maxi) = colnames(features)
  colnames(Fitted_site) = colnames(features)
  colnames(Residual) = colnames(features)
  colnames(eta_full) = colnames(features)

  # -----------------------------------------
  # 3. Construct nonlinear formula
  # -----------------------------------------

  if (ncol(X_nlin) > 0) {

    e = paste(
      paste0(
        "s(", colnames(X_nlin),
        ", bs='cr', k=", knot, ")"
      ),
      collapse = " + "
    )

  } else {

    e = NULL

  }

  # -----------------------------------------
  # 4. Construct linear formula
  # -----------------------------------------

  if (ncol(X_lin) > 0) {

    f = paste(colnames(X_lin), collapse = " + ")

  } else {

    f = NULL

  }

  # -----------------------------------------
  # 5. Fit feature-wise GAMM models
  # -----------------------------------------

  for (i in seq_len(p)) {

    y = features[, i]

    Xe = data.frame(
      y = y,
      X_nlin,
      X_lin,
      batch = batch,
      subid = subid,
      check.names = FALSE
    )

    predictors = c(
      "as.factor(batch)",
      e,
      f
    )

    predictors = predictors[
      !is.na(predictors) & nzchar(predictors)
    ]

    formula_text = paste(
      "y ~",
      paste(predictors, collapse = " + ")
    )

    model_formula = as.formula(formula_text)

    # Fit GAMM

    yur = gamm4(
      formula = model_formula,
      random = ~(1 | subid),
      data = Xe
    )

    # -----------------------------------------
    # 6. Extract fitted values
    # -----------------------------------------

    maxi[, i] = as.numeric(
      yur$gam$fitted.values
    )

    # -----------------------------------------
    # 7. Extract batch effects
    # -----------------------------------------

    Xbatch = model.matrix(
      ~ as.factor(batch),
      data = Xe
    )

    batch_cols = colnames(Xbatch)[
      colnames(Xbatch) != "(Intercept)"
    ]

    batch_coef = coef(yur$gam)[batch_cols]

    if (anyNA(batch_coef)) {
      stop(paste(
        "Could not extract batch coefficients for",
        colnames(features)[i]
      ))
    }

    # IMPORTANT:
    # Exclude the intercept.
    # Extract only the batch-specific coefficients.

    Fitted_site[, i] = as.numeric(
      Xbatch[, batch_cols, drop = FALSE] %*%
        batch_coef
    )

    # -----------------------------------------
    # 8. Extract subject random effects
    # -----------------------------------------

    eta_table = ranef(yur$mer)$subid

    subject_index = match(
      as.character(subid),
      rownames(eta_table)
    )

    if (anyNA(subject_index)) {
      stop(paste(
        "Missing random effects for feature",
        colnames(features)[i]
      ))
    }

    eta_obs = eta_table[subject_index, 1]

    eta_full[, i] = as.numeric(eta_obs)

    # -----------------------------------------
    # 9. Extract residual SD
    # -----------------------------------------

    stand[i] = sigma(yur$mer)

    if (!is.finite(stand[i]) || stand[i] <= 0) {
      stop(paste(
        "Invalid residual SD for feature",
        colnames(features)[i]
      ))
    }

    # -----------------------------------------
    # 10. Calculate standardized residuals
    # -----------------------------------------

    Residual[, i] = (
      y -
        (maxi[, i] - Fitted_site[, i]) -
        eta_obs
    ) / stand[i]

    if (any(!is.finite(Residual[, i]))) {
      stop(paste(
        "Non-finite residuals for feature",
        colnames(features)[i]
      ))
    }

    message("Fitting feature ", i, " of ", p)

  }

  # -----------------------------------------
  # 11. Prepare NeuroCombat data
  # -----------------------------------------

  dat_combat = t(Residual)

  feature_var = apply(dat_combat, 1, var)

  bad_features = which(
    !is.finite(feature_var) | feature_var <= 0
  )

  if (length(bad_features) > 0) {
    stop(paste(
      "Zero-variance features detected:",
      paste(colnames(features)[bad_features], collapse = ", ")
    ))
  }

  if (any(table(batch) < 2)) {
    stop("At least one batch has fewer than 2 observations.")
  }

  # -----------------------------------------
  # 12. Apply NeuroCombat
  # -----------------------------------------

  data.harmonized = neuroCombat(
    dat = dat_combat,
    batch = batch
  )

  dat = t(data.harmonized$dat.combat)

  # -----------------------------------------
  # 13. Restore original residual scale
  # -----------------------------------------

  for (i in seq_len(p)) {
    dat[, i] = dat[, i] * stand[i]
  }

  # -----------------------------------------
  # 14. Reconstruct harmonized data
  # -----------------------------------------

  harmonized = dat +
    (maxi - Fitted_site) +
    eta_full

  colnames(harmonized) = colnames(features)
  rownames(harmonized) = rownames(features)

  # -----------------------------------------
  # 15. Return results
  # -----------------------------------------

  return(list(
    harmonized = harmonized,
    residuals = Residual,
    fitted = maxi,
    batch_effect = Fitted_site,
    random_effects = eta_full,
    residual_sd = stand,
    combat = data.harmonized
  ))

}


#--------------------------
#EXAMPLE IN FITTING 
#--------------------------

knot = 45

ranef = simdata$subid

X_nlin = as.matrix(simdata$age)
colnames(X_nlin) = "Age"

# Your original nonlinear simulation did not include time.
# Include time here only if you want to adjust for it.

X_lin = NULL

batch = simdata$batch

features = as.matrix(simdata[, 6:25])

dr = nlongcombat(
  features = features,
  knot = knot,
  ranef = ranef,
  X_nlin = X_nlin,
  X_lin = X_lin,
  batch = batch
)

harmonized_data = dr$harmonized










