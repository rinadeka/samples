library(caret)
library(rjags)
library(coda)


###Model C 
# Load & Organize Data
df <- read.csv("Downloads/Multiband_2022_ndvimasks.csv")
df <- df[df$Res_cover >= 0 & df$Res_cover <= 1,]


# Scale features
Xall <- as.data.frame(scale(df[1:21]))
Yall <- df$Res_cover

# Set seed for reproducibility
set.seed(20240501)

# Create 5 folds
folds <- createFolds(Yall, k = 5)

# Initialize a list to store results
results <- list()

# Loop over each fold
for(k in 1:5) {
  # Indices for the training and test set
  train_indices <- unlist(folds[-k])
  test_indices <- folds[[k]]
  
  # Training and test sets
  Xf <- Xall[train_indices,]
  Yf <- Yall[train_indices]
  Xt <- Xall[test_indices,]
  Yt <- Yall[test_indices]
  
  # Number of Yp predictions to extract
  num_Yp <- length(test_indices)  # Dynamically set based on the number of test instances
  
  # PCA on training data
  PCA <- prcomp(Xf, scale. = FALSE)
  Xf_pca <- as.data.frame(PCA$x[,1:17])  # Adjust the number of components if needed
  Xp_pca <- as.data.frame(predict(PCA, newdata = Xt)[,1:17])
  
  # Define JAGS model
  model_string <- "
  model {
    for (i in 1:nf) {
      Yf[i] ~ dbeta(af[i], bf[i])
      af[i] <- muf[i] * tau
      bf[i] <- tau * (1 - muf[i])
      logit(muf[i]) <- alpha + inprod(Xf[i,], beta[])
    }
    
    # Priors
    for (j in 1:p) {
      beta[j] ~ dnorm(0, 0.001)
    }
    alpha ~ dnorm(0, 0.001)
    tau ~ dgamma(0.001, 0.001)

    # Posterior Prediction for validation set
    for (i in 1:np) {
      Yp[i] ~ dbeta(ap[i], bp[i])
      ap[i] <- mup[i] * tau
      bp[i] <- tau * (1 - mup[i])
      logit(mup[i]) <- alpha + inprod(Xp[i,], beta[])
    }
  }"
  
  # Prepare data for JAGS
  data_jags <- list(Yf = Yf, Xf = Xf_pca, Xp = Xp_pca, nf = nrow(Xf_pca), np = nrow(Xp_pca), p = ncol(Xf_pca))
  params <- c("alpha", "beta", "Yp")
  
  # Run JAGS model
  model <- jags.model(textConnection(model_string), data = data_jags)
  update(model, n.iter = 1000)  # Burn-in phase
  samples <- coda.samples(model, variable.names = params, n.iter = 5000)
  
  # Extract predictions
  samp_summary <- summary(samples)
  Yp_means <- sapply(1:num_Yp, function(i) {
    index_name <- paste0("Yp[", i, "]")
    if (index_name %in% rownames(samp_summary$statistics)) {
      return(samp_summary$statistics[index_name, "Mean"])
    } else {
      return(NA)  # Return NA if the index name is not found
    }
  })
  
  # Calculate metrics
  rmse <- sqrt(mean((Yt - Yp_means)^2, na.rm = TRUE))
  mae <- mean(abs(Yt - Yp_means), na.rm = TRUE)
  
  # Store results
  results[[k]] <- list(RMSE = rmse, MAE = mae)
}

# Summarize results
summary_statistics <- do.call(rbind, lapply(results, as.data.frame))
average_rmse <- mean(summary_statistics$RMSE, na.rm = TRUE)
average_mae <- mean(summary_statistics$MAE, na.rm = TRUE)

# Print summary
print(summary_statistics)
cat("Average RMSE:", average_rmse, "\n")
cat("Average MAE:", average_mae, "\n")



###Model D 


# Load & Organize Data
df <- read.csv("Downloads/Multiband_2022_ndvimasks.csv")
df <- df[df$Res_cover >= 0 & df$Res_cover <= 1,]

# Scale features
Xall <- as.data.frame(scale(df[1:21]))
Yall <- df$Res_cover

# Set seed for reproducibility
set.seed(20240501)

# Create 5 folds
folds <- createFolds(Yall, k = 5)

# Initialize a list to store results
results <- list()

# Loop over each fold
for(k in 1:5) {
  # Indices for the training and test set
  train_indices <- unlist(folds[-k])
  test_indices <- folds[[k]]
  
  # Training and test sets
  Xf <- Xall[train_indices,]
  Yf <- Yall[train_indices]
  Xt <- Xall[test_indices,]
  Yt <- Yall[test_indices]
  
  # Number of Yp predictions to extract
  num_Yp <- length(test_indices)  # Dynamically set based on the number of test instances
  
  # PCA on training data
  
  # PCA on training data
  PCA <- prcomp(Xf, scale. = FALSE)
  # Select components covering significant variance, let's assume first 5 components
  Xf_pca <- as.data.frame(PCA$x[,1:5])
  Xp_pca <- as.data.frame(predict(PCA, newdata = Xt)[,1:5])
  
  # Create quadratic terms for PCA components
  Xf_quad <- cbind(Xf_pca, Xf_pca^2)
  Xp_quad <- cbind(Xp_pca, Xp_pca^2)
  
  # Define JAGS model with quadratic terms
  model_string <- "
  model {
    for (i in 1:nf) {
      Yf[i] ~ dbeta(af[i], bf[i])
      af[i] <- muf[i] * tau
      bf[i] <- tau * (1 - muf[i])
      logit(muf[i]) <- alpha + inprod(Xf[i,], beta[])
    }
    
    # Priors
    for (j in 1:p) {
      beta[j] ~ dnorm(0, 0.001)
    }
    alpha ~ dnorm(0, 0.001)
    tau ~ dgamma(0.001, 0.001)

    # Posterior Prediction for validation set
    for (i in 1:np) {
      Yp[i] ~ dbeta(ap[i], bp[i])
      ap[i] <- mup[i] * tau
      bp[i] <- tau * (1 - mup[i])
      logit(mup[i]) <- alpha + inprod(Xp[i,], beta[])
    }
  }"
  
  # Prepare data for JAGS
  data_jags <- list(Yf = Yf, Xf = Xf_quad, Xp = Xp_quad, nf = nrow(Xf_quad), np = nrow(Xp_quad), p = ncol(Xf_quad))
  params <- c("alpha", "beta", "Yp")
  
  # Run JAGS model
  model <- jags.model(textConnection(model_string), data = data_jags)
  update(model, n.iter = 1000)  # Burn-in phase
  samples <- coda.samples(model, variable.names = params, n.iter = 5000)
  
  # Extract predictions
  samp_summary <- summary(samples)
  Yp_means <- sapply(1:num_Yp, function(i) {
    index_name <- paste0("Yp[", i, "]")
    if (index_name %in% rownames(samp_summary$statistics)) {
      return(samp_summary$statistics[index_name, "Mean"])
    } else {
      return(NA)  # Return NA if the index name is not found
    }
  })
  
  # Calculate metrics
  rmse <- sqrt(mean((Yt - Yp_means)^2, na.rm = TRUE))
  mae <- mean(abs(Yt - Yp_means), na.rm = TRUE)
  
  # Store results
  results[[k]] <- list(RMSE = rmse, MAE = mae)
}

# Summarize results
summary_statistics <- do.call(rbind, lapply(results, as.data.frame))
average_rmse <- mean(summary_statistics$RMSE, na.rm = TRUE)
average_mae <- mean(summary_statistics$MAE, na.rm = TRUE)

# Print summary
print(summary_statistics)
cat("Average RMSE:", average_rmse, "\n")
cat("Average MAE:", average_mae, "\n")