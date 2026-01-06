# set local directory for packages loading
custom_lib <- "/lustre/home/fdimari/R/x84_64-pc-linux-gnu-library/4.4"
.libPaths(c(custom_lib, .libPaths()))
require(glmnet)
require(mclust)
require(doParallel)
require(parallel)
# Custom functions
source("functions/design_costr.R")
source("functions/sim_fun_lasso.R")
source("functions/sim_fun_lrt.R")

load("data/europop.RData")

age <- c(0:99)
year <- c(1:40)
data_unpr <- expand.grid(age,year)
colnames(data_unpr) <- c("age","year")

year <- scale(year, center = FALSE)
age <- scale(age, center = FALSE)
data <- expand.grid(age,year)
colnames(data) <- c("age_scaled","year_scaled")
data <- cbind(data_unpr,data)
data$popatrisk <- do.call("rbind",replicate(length(year),europop, simplify = FALSE))$value
#
deg_age_full <- 7
deg_per_full <- 7
deg_coh_full <- 7
design_full <- design_costr(cbind(data$age_scaled,data$year_scaled),
                            deg_age_full,deg_per_full,deg_coh_full)
#
trend <- 0
#
if(trend==1){ # Full
  deg_age <- 4
  deg_per <- 2
  deg_coh <- 3
  design <- design_costr(cbind(data$age_scaled,data$year_scaled),
                         deg_age,deg_per,deg_coh)
  #
  true_labels <- numeric(deg_age_full + deg_per_full + deg_coh_full)
  true_labels[1:(deg_age+1)] <- 1
  true_labels[(deg_age_full+2):(deg_age_full + deg_per)] <- 1
  true_labels[(deg_age_full+1+deg_per_full):
                (deg_age_full+deg_per_full+deg_coh)] <- 1
  
}else if(trend == 0){ # Sparse
  deg_age <- 6
  deg_per <- 3
  deg_coh <- 4
  design <- design_costr(cbind(data$age_scaled,data$year_scaled),
                         deg_age,deg_per,deg_coh)
  true_labels <- numeric(deg_age_full + deg_per_full + deg_coh_full)
  true_labels[1]<-1
  true_labels[deg_age_full+1] <- 1
  true_labels[deg_age_full+deg_per] <- 1
  true_labels[deg_age_full+deg_per_full+deg_coh] <- 1
}else{ # Constant
  deg_age <- 0
  deg_per <- 0
  deg_coh <- 0
  design <- design_costr(cbind(data$age_scaled,data$year_scaled),
                         deg_age,deg_per,deg_coh)
  true_labels <- numeric(deg_age_full + deg_per_full + deg_coh_full)
  true_labels[1]<-1
}
n<-250
avcores <- parallel::detectCores()-1    # We always keep 1 spare core
ncores <- min(n, avcores)   

# Terastat
res_lrt <- mclapply(1:n, sim_fun_lrt, 
                design = design,
                design_full = design_full,
                data = data,
                true_labels = true_labels,
                trend = trend,
                mc.cores = ncores)

cat("End computations for stepwise procedure \n", file = "log/log.txt", append = TRUE)
##########################
res_lasso <- list()
i<-1
for(h in c(5,10,15,20)){
  res <- mclapply(1:n, sim_fun_lasso,
                  design = design,
                  design_full = design_full,
                  data = data,
                  true_labels = true_labels,
                  trend = trend,
                  h_max = h,
                  mc.cores = ncores)
  res_lasso[[i]] <- res
  i<-i+1
  cat("End computations for h= ", h,"\n", file = "log/log.txt", append = TRUE)
}

save.image(file="data/res_sparse.RData")