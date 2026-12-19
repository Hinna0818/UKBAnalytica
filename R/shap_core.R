#' Core XGBoost SHAP Computation
#'
#' @description
#' Unified TreeSHAP computation for XGBoost models, used by both final and legacy workflows.
#'
#' @param model XGBoost model object
#' @param X Feature matrix
#' @param feature_names Feature names
#' @param class_index Class index for multiclass models
#' @param outcome_type Outcome type: "continuous", "binary", or "multiclass"
#' @param class_level Class level name for output
#' @param train_rows Number of training rows (for background_n)
#' @param verbose Logical for progress messages
#'
#' @return List with shap_values, baseline, and metadata
#' @keywords internal
#' @noRd
.ukb_shap_xgboost_core <- function(model,
                                   X,
                                   feature_names,
                                   class_index = 1L,
                                   outcome_type = "continuous",
                                   class_level = NULL,
                                   train_rows = NULL,
                                   verbose = TRUE) {
  .check_ml_package("xgboost")

  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  storage.mode(X) <- "numeric"

  if (isTRUE(verbose)) {
    message(sprintf("Computing native TreeSHAP values for %d observations...", nrow(X)))
  }

  contrib <- .ukb_xgboost_contribution_matrix(
    model = model,
    X = X,
    feature_names = feature_names,
    class_index = class_index
  )

  bias_col <- ncol(contrib)
  shap_values <- contrib[, -bias_col, drop = FALSE]
  colnames(shap_values) <- feature_names

  # Determine explained class
  explained_class <- if (outcome_type == "binary") {
    class_level
  } else if (outcome_type == "multiclass") {
    class_level
  } else {
    NULL
  }

  list(
    shap_values = shap_values,
    baseline = mean(contrib[, bias_col], na.rm = TRUE),
    feature_names = feature_names,
    feature_values = as.data.frame(X, check.names = FALSE),
    outcome_type = outcome_type,
    class_level = explained_class,
    method = "treeshap",
    output_scale = if (outcome_type == "continuous") "response" else "margin",
    background_n = train_rows %||% nrow(X),
    local_accuracy_error = attr(contrib, "local_accuracy_error")
  )
}

#' Prepare Feature Matrix for SHAP
#'
#' @description
#' Unified feature matrix preparation for SHAP computation.
#'
#' @param data Data frame or matrix
#' @param feature_names Expected feature names
#' @param x_terms Optional model terms for final model workflow
#' @param xlevels Optional factor levels
#' @param contrasts Optional contrasts
#'
#' @return Numeric matrix
#' @keywords internal
#' @noRd
.ukb_shap_prepare_X <- function(data,
                                feature_names,
                                x_terms = NULL,
                                xlevels = NULL,
                                contrasts = NULL) {
  if (!is.null(x_terms)) {
    # Final model workflow with formula
    mf <- model.frame(x_terms, data = data, na.action = na.pass, xlev = xlevels)
    X <- model.matrix(x_terms, data = mf, contrasts.arg = contrasts)
    if ("(Intercept)" %in% colnames(X)) {
      X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    }

    # Align columns
    missing_cols <- setdiff(feature_names, colnames(X))
    if (length(missing_cols) > 0L) {
      add <- matrix(0, nrow = nrow(X), ncol = length(missing_cols))
      colnames(add) <- missing_cols
      X <- cbind(X, add)
    }
    extra_cols <- setdiff(colnames(X), feature_names)
    if (length(extra_cols) > 0L) {
      X <- X[, setdiff(colnames(X), extra_cols), drop = FALSE]
    }
    X <- X[, feature_names, drop = FALSE]
  } else {
    # Legacy workflow
    X <- as.data.frame(data)[, feature_names, drop = FALSE]
    X <- .ukb_shap_numeric_matrix(X)
  }

  storage.mode(X) <- "numeric"
  X
}

#' Validate SHAP Inputs
#'
#' @description
#' Common validation logic for SHAP functions.
#'
#' @param data Data frame
#' @param features Feature names
#' @param sample_n Optional sample size
#' @param verbose Logical
#'
#' @return List with validated X and indices
#' @keywords internal
#' @noRd
.ukb_shap_validate_and_sample <- function(data,
                                          features,
                                          sample_n = NULL,
                                          verbose = TRUE) {
  data <- as.data.frame(data)
  missing_features <- setdiff(features, names(data))
  if (length(missing_features) > 0L) {
    stop("SHAP data is missing feature column(s): ",
         paste(missing_features, collapse = ", "), call. = FALSE)
  }

  X <- data[, features, drop = FALSE]
  feature_values <- X

  if (!is.null(sample_n) && sample_n < nrow(X)) {
    idx <- sample(nrow(X), sample_n)
    X <- X[idx, , drop = FALSE]
    feature_values <- feature_values[idx, , drop = FALSE]
    if (isTRUE(verbose)) {
      message(sprintf("Using %d sampled observations for SHAP", sample_n))
    }
  }

  list(X = X, feature_values = feature_values)
}
