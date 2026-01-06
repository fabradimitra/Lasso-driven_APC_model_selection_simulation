lasso_driven_selection <- function(h_max, true_labels,
                                   data, design_full){
  # Model selection LASSO
  ensamble_coef <- matrix(0, nrow = h_max, 
                          ncol = length(true_labels))
  for(h in c(1:h_max)){
    train_idx <- which(data$year<=30-h)
    valid_idx <- which((data$year<=30)&(data$year>30-h))
    train_matr <- design_full[train_idx,]
    valid_matr <- design_full[valid_idx,]
    train_data <- data[train_idx,]
    valid_data <- data[valid_idx,]
    
    response_pois <- train_data$inc_cases/train_data$popatrisk
    weights_glm <- train_data$popatrisk
    
    # Only used for covariate selection.
    glmnet_res <- glmnet(x = train_matr[,-1], 
                         y = response_pois,
                         family = poisson(link = "logit"), 
                         weights = weights_glm)
    
    
    lambda_seq <- glmnet_res[["lambda"]]
    mse_seq <- c()
    for(lam in lambda_seq){
      coef_cur <- as.numeric(coef(glmnet_res, s = lam))
      active_idx <- which(coef_cur != 0)
      
      train_df <- as.data.frame(train_matr[, active_idx, drop = FALSE])
      colnames(train_df) <- paste0("V", active_idx)
      train_df$response_pois <- response_pois
      
      formula <- as.formula(paste("response_pois ~ - 1 + ", 
                                  paste(colnames(train_df)[-length(colnames(train_df))], 
                                        collapse = " + ")))
      
      relaxed_fit <- glm(formula, data = train_df,
                         family = poisson(link = "logit"),
                         weights = weights_glm)
      
      # Predict on the validation set
      valid_df <- as.data.frame(valid_matr[, active_idx, drop = FALSE])
      colnames(valid_df) <- paste0("V", active_idx)
      predicted_rates <- predict(relaxed_fit, newdata = valid_df, type = "response")
      # Calculate MSE
      mse_cur <- mean((predicted_rates - valid_data$rates)^2)
      mse_seq <- c(mse_seq, mse_cur)
    }
    # 
    lambda_opt <- lambda_seq[which.min(mse_seq)]
    coef_opt <- as.numeric(coef(glmnet_res, s = lambda_opt))
    est_labels <- coef_opt
    est_labels[est_labels != 0] <- 1
    ensamble_coef[h,] <- est_labels
  }
  colMeans(ensamble_coef)*100
  active_idx <- which(colMeans(ensamble_coef)*100>=50)
  est_labels <- numeric(length(coef_opt))
  est_labels[active_idx] <- 1
  #
  pred_idx <- which(data$year<=30)
  design_pred <- design_full[pred_idx,]
  pred_data <- data[pred_idx,]
  design_df <- as.data.frame(design_pred[, active_idx, drop = FALSE])
  colnames(design_df) <- paste0("V", active_idx)
  
  response_pois <- pred_data$inc_cases/pred_data$popatrisk
  weights_glm <- pred_data$popatrisk
  design_df$response_pois <- response_pois
  formula <- as.formula(paste("response_pois ~ - 1 + ", 
                              paste(colnames(design_df)[-length(colnames(design_df))], 
                                    collapse = " + ")))
  res <- glm(formula,
             data = design_df,
             family = poisson(link = "logit"),
             weights = weights_glm)
  return(list(selected_vars = est_labels, model = res))
}