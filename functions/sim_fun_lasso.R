sim_fun_lasso <- function(i, design, design_full, data, 
                          true_labels, trend, h_max){
  source("functions/logistic.R", local = TRUE)
  source("functions/lasso_driven_selection.R", local = TRUE)
  ##################################
  # Data generation
  set.seed(i)
  coefs <- numeric(length(true_labels))
  if(trend==0){
    coefs[1] <- -1.5
  }else{
    coefs[1] <- ifelse(trend==-1,-runif(1)-0.5,-1)
  }
  coefs[2:8] <- runif(7)*(0.03) + 0.01
  coefs[9:14] <- -runif(6)*0.01
  coefs[15:21] <- rnorm(7)*0.01
  sel <- as.logical(true_labels)
  rates <- logistic(as.matrix(design_full[,sel])%*%coefs[sel])
  inc_cases <- rpois(dim(data)[1], lambda = rates[,1]*data$popatrisk)
  data$rates <- rates[,1]
  data$inc_cases <- inc_cases
  # If we have more incident cases than population at risk
  data[which(data$popatrisk<data$inc_cases),7]<-data[which(data$popatrisk<data$inc_cases),5]
  ##################################
  # LASSO drive selection
  lasso_res <- lasso_driven_selection(h_max, true_labels,
                                      data, design_full)
  ##################################
  # MSE in the test set
  test_idx <- which(data$year>30)
  test_data <- data[test_idx,]
  test_matr <- design_full[test_idx,]
  #
  active_var <- which(lasso_res$selected_vars != 0)
  test_df <- as.data.frame(test_matr[, active_var, drop = FALSE])
  colnames(test_df) <- paste0("V", active_var)
  predicted_rates <- predict(lasso_res$model, newdata = test_df, type = "response")
  # Calculate MSE
  mse <- mean((predicted_rates - test_data$rates)^2)
  # Write log
  cat(i, mse, file="log/log.txt", sep = " ; ", append = TRUE)
  write("\n",file="log/log.txt",append=TRUE)
  #
  return(list(selected_vars = lasso_res$selected_vars, mse = mse))
}