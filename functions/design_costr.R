design_costr <- function(data, n1, n2, n3){
  j <- 2
  if((n1>0)&(n2>0)&(n3>0)){
    design <- matrix(0,nrow=dim(data)[1],
                       ncol = n1+n2+n3) 
    design[,1] <- 1 # column of ones
    for(k in c(1:n1)){
      design[,j] <- data[,1]^k
      j <- j + 1
    }
    if(n2>1){
      for(k in c(2:n2)){ # Do not fit linear term for period
        design[,j] <- data[,2]^k
        j <- j + 1
      }
    }
    for(k in c(1:n3)){
      design[,j] <- (data[,2]-data[,1])^k
      j <- j + 1
    }
  }else{
    design <- matrix(0,nrow=dim(data)[1],
                       ncol = n1+n2+n3+1)
    design[,1] <- 1
    if(n1>0){
      for(k in c(1:n1)){
        design[,j] <- data[,1]^k
        j <- j + 1
      }
    }
    if(n2>0){
      for(k in c(1:n2)){ # Can allow for the linear term for period
        design[,j] <- data[,2]^k
        j <- j + 1
      }
    }
    if(n3>0){
      for(k in c(1:n3)){
        design[,j] <- (data[,2]-data[,1])^k
        j <- j + 1
      }
    } 
  }
  return(design)
}