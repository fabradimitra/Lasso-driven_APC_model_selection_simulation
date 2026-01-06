sim_fun_lrt <- function(i, design, design_full, data, 
                        true_labels, trend){
  source("functions/logistic.R", local = TRUE)
  source("functions/forward_stepwise_lrt.R", local = TRUE)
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
  # Model selection Forward stepwise
  stepwise_res <- forward_stepwise_lrt(data, design_full)
  ##################################
  # MSE in the test set
  test_idx <- which(data$year>30)
  test_data <- data[test_idx,]
  test_matr <- design_full[test_idx,]
  active_var <- which(stepwise_res$selected_vars != 0)
  if(length(active_var[-1])==0){ # If only intercept
    predicted_rates <- logistic(rep(1,dim(test_matr)[1])*(coef(stepwise_res$model)[1]))
  }else{
    test_df <- as.data.frame(test_matr[, active_var[-1], drop = FALSE])
    colnames(test_df) <- paste0("V", active_var[-1])
    predicted_rates <- predict(stepwise_res$model, newdata = test_df, type = "response")
  }
  # Calculate MSE
  mse <- mean((predicted_rates - test_data$rates)^2)
  # Write log
  cat(i, mse, file="log/log.txt", sep = " ; ", append = TRUE)
  write("\n",file="log/log.txt",append=TRUE)
  #
  return(list(selected_vars = stepwise_res$selected_vars, mse = mse))
}