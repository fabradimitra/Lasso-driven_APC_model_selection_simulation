forward_stepwise_lrt <- function(data, design_full){
  design_tv <- design_full[which(data$year<=30),]
  data_tv <- data[which(data$year<=30),]
  df_tv <- as.data.frame(design_tv)[,-1]
  response_pois <- data_tv$inc_cases/data_tv$popatrisk
  weights_glm <- data_tv$popatrisk
  data_tv$response_pois <- response_pois
  # Step 1: Start with the null model (intercept only)
  null_model <- glm(response_pois ~ 1,
                    data = df_tv,
                    family = poisson(link = "logit"),
                    weights = weights_glm)
  # Step 2: Define full set of predictors
  predictors <- setdiff(names(df_tv), "response_pois")
  # Initialize
  current_model <- null_model
  current_vars <- c()
  remaining_vars <- predictors
  alpha <- 0.05  # significance level for LRT
  
  repeat {
    lrt_pvals <- c()
    
    # Try adding each remaining variable and compute LRT
    for (var in remaining_vars) {
      candidate_formula <- as.formula(paste("response_pois ~", 
                                            paste(c(current_vars, var), collapse = " + ")))
      candidate_model <- glm(candidate_formula, 
                             data = df_tv,
                             family = poisson(link = "logit"),
                             weights = weights_glm)
      
      # Likelihood Ratio Test
      test <- anova(current_model, candidate_model, test = "LRT")
      lrt_pvals[var] <- test$`Pr(>Chi)`[2]
    }
    
    # Check if any variable meets the significance threshold
    if (all(is.na(lrt_pvals)) || min(lrt_pvals, na.rm = TRUE) > alpha) {
      break  # No significant improvement
    }
    # Add the variable with the smallest p-value
    best_var <- names(which.min(lrt_pvals))
    current_vars <- c(current_vars, best_var)
    remaining_vars <- setdiff(remaining_vars, best_var)
    
    # Update the model
    current_model <- glm(as.formula(paste("response_pois ~",
                                          paste(current_vars, collapse = " + "))), 
                         data = df_tv,
                         family = poisson(link = "logit"),
                         weights = weights_glm)
  }
  sel <- numeric(dim(design_tv)[2])
  sel[c(1,as.numeric(gsub("V", "", current_vars)))]<- 1
  return(list(selected_vars = sel,
              model = current_model))
}