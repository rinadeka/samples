library(rjags)
library(stats)
library(olsrr)
library(sensitivity)
# Load & Organize Data ===================================================================
df <- read.csv('Multiband_2022_ndvimasks.csv')
summary(df)
df <- df[,c(1:10,12:22,11)]  # move response to last column
summary(df)

# remove any negative response values
df <- df[-which(df$Res_cover<0),]
df <- df[-which(df$Res_cover>1),]
summary(df)

# separate data into response and variables then center and scale variables
Yall <- df$Res_cover                    # all observed responses
Xall <- as.data.frame(scale(df[1:21]))  # scaled features
summary(Xall)

# split data into fit, test, and predict subsets
set.seed(20240501)
tst_num <- round(0.3*length(Yall),0)          # num of test observations
tst_idx <- sample.int(length(Yall), tst_num)  # random split
Yf_b <- Yall[-tst_idx]                        # fit response
Xf_b <- Xall[-tst_idx,]                       # fit variables scaled
Yt   <- Yall[tst_idx]                         # test response
Xt_b <- Xall[tst_idx,]   

# sensitivity analysis
morris(model=fq_model, factors=21, r=4, design=list(type="oat", levels=5, grid.jump=3))


 


# Model A: Logit(Y), BLR, Gaussian Prior, All Variables ==================================
# specify variables
Yf <- log(Yf_b/(1-Yf_b))  # logit transformed response
Xf <- Xf_b
Xp <- Xt_b
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)

# initialize with frequentist coefficient estimates
fq_model <- lm(Yf ~ ., data=Xf)
fq_sum   <- summary(fq_model)
est      <- fq_sum$coefficients[,1]

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p)
inits  <- list(alpha=est[1], beta=est[2:p])
params <- c('alpha','beta','Yp','Yfs')
burn   <- 1e3
s      <- 5e4
chains <- 2
thin   <- 5

set.seed(20240501)
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dnorm(muf[i], tau)
    muf[i] <- alpha + inprod(Xf[i,], beta[])
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ dnorm(0, 0.001)
  }
  alpha ~ dnorm(0, 0.001)
  tau ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dnorm(mup[i], tau)
    mup[i] <- alpha + inprod(Xp[i,], beta[])
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dnorm(muf[i], tau)
  }
}')
# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np + 1
b <- a + p
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
rownames(sum$statistics)[a:b] <- c('alpha', colnames(Xf))
rownames(sum$quantiles)[a:b]  <- c('alpha', colnames(Xf))

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- 1/(1+exp(-sum$statistics[(nf+1):(nf+np),1])) # expit transformed predictions/intervals
Yt_l   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),1]))
Yt_u   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),5]))

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- 1/(1+exp( -rbind(samples[[1]][,1:nf], samples[[2]][,1:nf]) ))
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,1300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}

# goodness of fit chi-sq
bins  <- 10
dof   <- bins-1
ns    <- nrow(Yfs)
chi_t <- max( c(max(Yf), max(Yfs)) )
chi_e <- 0
chi_s <- 0
chi_p <- 0
chi_o <- matrix(NA, nrow=ns, ncol=bins)
for(i in 1:bins){
  chi_e[i] <- sum( ((i-1)*chi_t/bins)<Yf & Yf<=(i*chi_t/bins) )
}
for(j in 1:ns){
  for(i in 1:bins){
    chi_o[j,i] <- sum( ((i-1)*chi_t/bins)<Yfs[j,] & Yfs[j,]<=(i*chi_t/bins) )
  }
  chi_s[j] <- sum( (chi_o[j,] - chi_e)^2/chi_e )
  chi_p[j] <- 1 - pchisq(chi_s[j], dof)
}

chi_ot <- colSums(chi_o)
chi_et <- chi_e*ns
chi_st <- sum( (chi_ot - chi_et)^2/chi_et )
chi_pt <- 1 - pchisq(chi_st, dof)

# goodness of fit kolmogorov-smirnov
ks <- 0
for(i in 1:ns){
  ks[i] <- ks.test(Yf, Yfs[i,])$p.value
}

# goodness of fit plot
plot(NA, xlim=c(0,1), ylim=c(0,1.6),
     main='Response Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(density(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.01))
}
lines(density(Yf), lwd=2, lty=1, col=3)
lines(density(Yt), lwd=2, lty=1, col=4)
legend('topleft', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

plot(NA, xlim=c(0,1), ylim=c(0,1),
     main='Response  Cumulative Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(ecdf(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.005))
}
lines(ecdf(Yf), lwd=2, lty=1, col=3)
lines(ecdf(Yt), lwd=2, lty=1, col=4)
legend('left', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

# goodness of fit - PIT
pit  <- rep(0,np)
for(i in 1:np){
  pit[i] <- mean(Yfs[,i] < Yt[i])
}

# summary of model comparison data
A_gel  <- gel$mpsrf
A_conv <- ESS[which(ESS<1e3)]
A_dic  <- DIC
A_coef <- cbind(b_hat, b_l, b_u)
A_pred <- cbind(Yt_hat, Yt_l, Yt_u)
A_comp <- c(RMSE, MAE, cover)
A_pval <- pval
A_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
A_ks   <- c(mean(ks), min(ks), max(ks))
A_pit  <- pit
A_res  <- res



# Model B: Logit(Y), Quadratic, Gaussian Prior, All Variables ============================
# specify variables
Yf <- log(Yf_b/(1-Yf_b))  # logit transformed response
Xf <- cbind(Xf_b, Xf_b^2)
Xp <- cbind(Xt_b, Xt_b^2)
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)
colnames(Xf)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')
colnames(Xp)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')

# initialize with frequentist coefficient estimates
fq_model <- lm(Yf ~ ., data=Xf)
fq_sum   <- summary(fq_model)
fq_est      <- fq_sum$coefficients[,1]

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p)
inits  <- list(alpha=fq_est[1], beta=fq_est[2:p])
params <- c('alpha','beta','Yp','Yfs')
burn   <- 1e3
s      <- 5e4
chains <- 2
thin   <- 5

set.seed(20240501)
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dnorm(muf[i], tau)
    muf[i] <- alpha + inprod(Xf[i,], beta[])
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ dnorm(0, 0.001)
  }
  alpha ~ dnorm(0, 0.001)
  tau ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dnorm(mup[i], tau)
    mup[i] <- alpha + inprod(Xp[i,], beta[])
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dnorm(muf[i], tau)
  }
}')
# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np + 1
b <- a + p
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
rownames(sum$statistics)[a:b] <- c('alpha', colnames(Xf))
rownames(sum$quantiles)[a:b]  <- c('alpha', colnames(Xf))

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- 1/(1+exp(-sum$statistics[(nf+1):(nf+np),1])) # expit transformed predictions/intervals
Yt_l   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),1]))
Yt_u   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),5]))

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- 1/(1+exp( -rbind(samples[[1]][,1:nf], samples[[2]][,1:nf]) ))
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,1300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}

# goodness of fit chi-sq
bins  <- 10
dof   <- bins-1
ns    <- nrow(Yfs)
chi_t <- max( c(max(Yf), max(Yfs)) )
chi_e <- 0
chi_s <- 0
chi_p <- 0
chi_o <- matrix(NA, nrow=ns, ncol=bins)
for(i in 1:bins){
  chi_e[i] <- sum( ((i-1)*chi_t/bins)<Yf & Yf<=(i*chi_t/bins) )
}
for(j in 1:ns){
  for(i in 1:bins){
    chi_o[j,i] <- sum( ((i-1)*chi_t/bins)<Yfs[j,] & Yfs[j,]<=(i*chi_t/bins) )
  }
  chi_s[j] <- sum( (chi_o[j,] - chi_e)^2/chi_e )
  chi_p[j] <- 1 - pchisq(chi_s[j], dof)
}

chi_ot <- colSums(chi_o)
chi_et <- chi_e*ns
chi_st <- sum( (chi_ot - chi_et)^2/chi_et )
chi_pt <- 1 - pchisq(chi_st, dof)

# goodness of fit kolmogorov-smirnov
ks <- 0
for(i in 1:ns){
  ks[i] <- ks.test(Yf, Yfs[i,])$p.value
}

# goodness of fit plot
plot(NA, xlim=c(0,1), ylim=c(0,1.6),
     main='Response Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(density(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.01))
}
lines(density(Yf), lwd=2, lty=1, col=3)
lines(density(Yt), lwd=2, lty=1, col=4)
legend('topleft', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

plot(NA, xlim=c(0,1), ylim=c(0,1),
     main='Response  Cumulative Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(ecdf(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.005))
}
lines(ecdf(Yf), lwd=2, lty=1, col=3)
lines(ecdf(Yt), lwd=2, lty=1, col=4)
legend('left', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

# goodness of fit - PIT
pit  <- rep(0,np)
for(i in 1:np){
  pit[i] <- mean(Yfs[,i] < Yt[i])
}

# summary of model comparison data
B_gel  <- gel$mpsrf
B_conv <- ESS[which(ESS<1e3)]
B_dic  <- DIC
B_coef <- cbind(b_hat, b_l, b_u)
B_pred <- cbind(Yt_hat, Yt_l, Yt_u)
B_comp <- c(RMSE, MAE, cover)
B_pval <- pval
B_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
B_ks   <- c(mean(ks), min(ks), max(ks))
B_pit  <- pit
B_res  <- res


# Model C: Beta Regression, Gaussian Prior, All Variables ================================
PCA <- prcomp(Xall, scale=FALSE)
summary(PCA)

# take components responsible for > 99.5% variance
X_pca <- as.data.frame(PCA$x[,1:17])

# specify variables
Yf <- Yf_b
Xf <- as.data.frame(X_pca[-tst_idx,])
Xp <- as.data.frame(X_pca[tst_idx,])
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)

# specify variables
Yf <- Yf_b
Xf <- Xf_b
Xp <- Xt_b
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p)
params <- c('alpha','beta','Yp','Yfs')
inits  <- NULL
burn   <- 1e3
s      <- 1e4
chains <- 2
thin   <- 5

set.seed(20240501)
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dbeta(af[i], bf[i])
    af[i] <- muf[i]*tau
    bf[i] <- tau*(1 - muf[i])
    logit(muf[i]) <- alpha + inprod(Xf[i,], beta[])
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ dnorm(0, 0.001)
  }
  alpha ~ dnorm(0, 0.001)
  tau ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dbeta(ap[i], bp[i])
    ap[i] <- mup[i]*tau
    bp[i] <- tau*(1 - mup[i])
    logit(mup[i]) <- alpha + inprod(Xp[i,], beta[])
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dbeta(af[i], bf[i])
  }
}')
# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np + 1
b <- a + p
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
rownames(sum$statistics)[a:b] <- c('alpha', colnames(Xf))
rownames(sum$quantiles)[a:b]  <- c('alpha', colnames(Xf))

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- sum$statistics[(nf+1):(nf+np),1]
Yt_l   <- sum$quantiles[(nf+1):(nf+np),1]
Yt_u   <- sum$quantiles[(nf+1):(nf+np),5]

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- rbind(samples[[1]][,1:nf], samples[[2]][,1:nf])
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,1300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}

# goodness of fit chi-sq
bins  <- 10
dof   <- bins-1
ns    <- nrow(Yfs)
chi_t <- max( c(max(Yf), max(Yfs)) )
chi_e <- 0
chi_s <- 0
chi_p <- 0
chi_o <- matrix(NA, nrow=ns, ncol=bins)
for(i in 1:bins){
  chi_e[i] <- sum( ((i-1)*chi_t/bins)<Yf & Yf<=(i*chi_t/bins) )
}
for(j in 1:ns){
  for(i in 1:bins){
    chi_o[j,i] <- sum( ((i-1)*chi_t/bins)<Yfs[j,] & Yfs[j,]<=(i*chi_t/bins) )
  }
  chi_s[j] <- sum( (chi_o[j,] - chi_e)^2/chi_e )
  chi_p[j] <- 1 - pchisq(chi_s[j], dof)
}

chi_ot <- colSums(chi_o)
chi_et <- chi_e*ns
chi_st <- sum( (chi_ot - chi_et)^2/chi_et )
chi_pt <- 1 - pchisq(chi_st, dof)


# goodness of fit kolmogorov-smirnov
ks <- 0
for(i in 1:ns){
  ks[i] <- ks.test(Yf, Yfs[i,])$p.value
}

# goodness of fit plot
plot(NA, xlim=c(0,1), ylim=c(0,1.6),
     main='Response Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(density(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.01))
}
lines(density(Yf), lwd=2, lty=1, col=3)
lines(density(Yt), lwd=2, lty=1, col=4)
legend('topleft', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

plot(NA, xlim=c(0,1), ylim=c(0,1),
     main='Response  Cumulative Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(ecdf(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.005))
}
lines(ecdf(Yf), lwd=2, lty=1, col=3)
lines(ecdf(Yt), lwd=2, lty=1, col=4)
legend('left', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

# goodness of fit - PIT
pit  <- rep(0,np)
for(i in 1:np){
  pit[i] <- mean(Yfs[,i] < Yt[i])
}

# summary of model comparison data
C_gel  <- gel$mpsrf
C_conv <- ESS[which(ESS<1e3)]
C_dic  <- DIC
C_coef <- cbind(b_hat, b_l, b_u)
C_pred <- cbind(Yt_hat, Yt_l, Yt_u)
C_comp <- c(RMSE, MAE, cover)
C_pval <- pval
C_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
C_ks   <- c(mean(ks), min(ks), max(ks))
C_pit  <- pit
C_res  <- res


# Model D: Beta Regression, Quadratic, Gaussian Prior, All Variables =====================
# save/load workspace
# save.image('./md_polypca.RData')
# load('./md_polypca.RData')

# take components responsible for sufficient variance
PCA <- prcomp(Xall, scale=FALSE)
summary(PCA)
X_pca <- as.data.frame(PCA$x[,1:5])

# specify polynomial expansion variables
X_poly <- as.data.frame(poly(as.matrix(X_pca), degree=2, raw=T))
Yf <- Yf_b
Xf <- X_poly[-tst_idx,]
Xp <- X_poly[tst_idx,]
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)

# specify pca variables
Yf <- Yf_b
Xf <- cbind(as.data.frame(X_pca[-tst_idx,]),
            as.data.frame(X_pca[-tst_idx,])^2)
Xp <- cbind(as.data.frame(X_pca[tst_idx,]),
            as.data.frame(X_pca[tst_idx,])^2)
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)
colnames(Xf)[(p/2+1):p] <- paste(colnames(X_pca), '2', sep='_')
colnames(Xp)[(p/2+1):p] <- paste(colnames(X_pca), '2', sep='_')

# specify quadratic variables
Yf <- Yf_b
Xf <- cbind(Xf_b, Xf_b^2)
Xp <- cbind(Xt_b, Xt_b^2)
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)
colnames(Xf)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')
colnames(Xp)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p)
params <- c('alpha','beta','Yp','Yfs')
inits  <- NULL
burn   <- 1e3
s      <- 1e4
chains <- 2
thin   <- 5

set.seed(20240501)
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dbeta(af[i], bf[i])
    af[i] <- muf[i]*tau
    bf[i] <- tau*(1 - muf[i])
    logit(muf[i]) <- alpha + inprod(Xf[i,], beta[])
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ dnorm(0, 0.001)
  }
  alpha ~ dnorm(0, 0.001)
  tau ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dbeta(ap[i], bp[i])
    ap[i] <- mup[i]*tau
    bp[i] <- tau*(1 - mup[i])
    logit(mup[i]) <- alpha + inprod(Xp[i,], beta[])
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dbeta(af[i], bf[i])
  }
}')
# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np + 1
b <- a + p
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
rownames(sum$statistics)[a:b] <- c('alpha', colnames(Xf))
rownames(sum$quantiles)[a:b]  <- c('alpha', colnames(Xf))

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- sum$statistics[(nf+1):(nf+np),1]
Yt_l   <- sum$quantiles[(nf+1):(nf+np),1]
Yt_u   <- sum$quantiles[(nf+1):(nf+np),5]

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- rbind(samples[[1]][,1:nf], samples[[2]][,1:nf])
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}

# goodness of fit chi-sq
bins  <- 10
dof   <- bins-1
ns    <- nrow(Yfs)
chi_t <- max( c(max(Yf), max(Yfs)) )
chi_e <- 0
chi_s <- 0
chi_p <- 0
chi_o <- matrix(NA, nrow=ns, ncol=bins)
for(i in 1:bins){
  chi_e[i] <- sum( ((i-1)*chi_t/bins)<Yf & Yf<=(i*chi_t/bins) )
}
for(j in 1:ns){
  for(i in 1:bins){
    chi_o[j,i] <- sum( ((i-1)*chi_t/bins)<Yfs[j,] & Yfs[j,]<=(i*chi_t/bins) )
  }
  chi_s[j] <- sum( (chi_o[j,] - chi_e)^2/chi_e )
  chi_p[j] <- 1 - pchisq(chi_s[j], dof)
}

chi_ot <- colSums(chi_o)
chi_et <- chi_e*ns
chi_st <- sum( (chi_ot - chi_et)^2/chi_et )
chi_pt <- 1 - pchisq(chi_st, dof)

# goodness of fit kolmogorov-smirnov
ks <- 0
for(i in 1:ns){
  ks[i] <- ks.test(Yf, Yfs[i,])$p.value
}

# goodness of fit plot
plot(NA, xlim=c(0,1), ylim=c(0,1.6),
     main='Response Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(density(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.01))
}
lines(density(Yf), lwd=2, lty=1, col=3)
lines(density(Yt), lwd=2, lty=1, col=4)
legend('topleft', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

plot(NA, xlim=c(0,1), ylim=c(0,1),
     main='Response  Cumulative Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(ecdf(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.005))
}
lines(ecdf(Yf), lwd=2, lty=1, col=3)
lines(ecdf(Yt), lwd=2, lty=1, col=4)
legend('left', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

# goodness of fit - PIT
pit  <- rep(0,np)
for(i in 1:np){
  pit[i] <- mean(Yfs[,i] < Yt[i])
}

# summary of model comparison data
D_gel  <- gel$mpsrf
D_conv <- ESS[which(ESS<1e3)]
D_dic  <- DIC
D_coef <- cbind(b_hat, b_l, b_u)
D_pred <- cbind(Yt_hat, Yt_l, Yt_u)
D_comp <- c(RMSE, MAE, cover)
D_pval <- pval
D_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
D_ks   <- c(mean(ks), min(ks), max(ks))
D_pit  <- pit
D_res  <- res




# Model E: Student-t, Squared Feature, Bayesian LASSO Prior, All Variables ====================
# specify variables
Yf <- log(Yf_b/(1-Yf_b))  # logit transformed response
Xf <- cbind(Xf_b, Xf_b^2)
Xp <- cbind(Xt_b, Xt_b^2)
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)
colnames(Xf)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')
colnames(Xp)[(p/2+1):p] <- paste(colnames(Xf_b), '2', sep='_')

# initialize with frequentist coefficient estimates
fq_model <- lm(Yf ~ ., data=Xf)
fq_sum   <- summary(fq_model)
fq_est      <- fq_sum$coefficients[,1]

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p)
inits  <- list(alpha=fq_est[1], beta=fq_est[2:p])
params <- c('alpha','beta','Yp','Yfs')
burn   <- 1e3
s      <- 5e4
chains <- 2
thin   <- 5

set.seed(20240501)
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dt(muf[i], tau, nu)
    muf[i] <- alpha + inprod(Xf[i,], beta[])
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ ddexp(0, tau*taub)
  }
  alpha ~ dnorm(0, 0.001)
  tau   ~ dgamma(0.001, 0.001)
  taub  ~ dgamma(0.001, 0.001)
  nu    ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dt(mup[i], tau, nu)
    mup[i] <- alpha + inprod(Xp[i,], beta[])
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dt(muf[i], tau, nu)
  }
}')
# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np + 1
b <- a + p
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
rownames(sum$statistics)[a:b] <- c('alpha', colnames(Xf))
rownames(sum$quantiles)[a:b]  <- c('alpha', colnames(Xf))

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- 1/(1+exp(-sum$statistics[(nf+1):(nf+np),1])) # expit transformed predictions/intervals
Yt_l   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),1]))
Yt_u   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),5]))

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- 1/(1+exp( -rbind(samples[[1]][,1:nf], samples[[2]][,1:nf]) ))
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,1300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}

# goodness of fit chi-sq
bins  <- 10
dof   <- bins-1
ns    <- nrow(Yfs)
chi_t <- max( c(max(Yf), max(Yfs)) )
chi_e <- 0
chi_s <- 0
chi_p <- 0
chi_o <- matrix(NA, nrow=ns, ncol=bins)
for(i in 1:bins){
  chi_e[i] <- sum( ((i-1)*chi_t/bins)<Yf & Yf<=(i*chi_t/bins) )
}
for(j in 1:ns){
  for(i in 1:bins){
    chi_o[j,i] <- sum( ((i-1)*chi_t/bins)<Yfs[j,] & Yfs[j,]<=(i*chi_t/bins) )
  }
  chi_s[j] <- sum( (chi_o[j,] - chi_e)^2/chi_e )
  chi_p[j] <- 1 - pchisq(chi_s[j], dof)
}

chi_ot <- colSums(chi_o)
chi_et <- chi_e*ns
chi_st <- sum( (chi_ot - chi_et)^2/chi_et )
chi_pt <- 1 - pchisq(chi_st, dof)

# goodness of fit kolmogorov-smirnov
ks <- 0
for(i in 1:ns){
  ks[i] <- ks.test(Yf, Yfs[i,])$p.value
}

# goodness of fit plot
plot(NA, xlim=c(0,1), ylim=c(0,1.6),
     main='Response Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(density(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.01))
}
lines(density(Yf), lwd=2, lty=1, col=3)
lines(density(Yt), lwd=2, lty=1, col=4)
legend('topleft', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

plot(NA, xlim=c(0,1), ylim=c(0,1),
     main='Response  Cumulative Distribution', xlab='Y = CRC', ylab='Density')
for(i in 1:ns){
  lines(ecdf(Yfs[i,]), lwd=1, lty=1, col=rgb(0,0,0,alpha=0.005))
}
lines(ecdf(Yf), lwd=2, lty=1, col=3)
lines(ecdf(Yt), lwd=2, lty=1, col=4)
legend('left', bty='n', lwd=c(2,2,1), lty=c(1,1,1), col=c(3,4,1),
       legend=c('Fit','Test','Prediction'))

# goodness of fit - PIT
pit  <- rep(0,np)
for(i in 1:np){
  pit[i] <- mean(Yfs[,i] < Yt[i])
}

# summary of model comparison data
E_gel  <- gel$mpsrf
E_conv <- ESS[which(ESS<1e3)]
E_dic  <- DIC
E_coef <- cbind(b_hat, b_l, b_u)
E_pred <- cbind(Yt_hat, Yt_l, Yt_u)
E_comp <- c(RMSE, MAE, cover)
E_nu   <- nu_hat
E_pval <- pval
E_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
E_ks   <- c(mean(ks), min(ks), max(ks))
E_pit  <- pit
E_res  <- res

# Model F: Random Effects(Slope Only)

# Model F: Random Effects, BLR, Gaussian Prior, All Variables

#converting the 'lon' feature to categorical, no need if you already have a categorical feature
# Using cut() to categorize into 4 equal intervals
n_c = 4
lon_groups <- cut(df$lon, breaks = n_c, labels = FALSE)  # labels = FALSE to get integer labels

Yf <- log(Yf_b/(1-Yf_b))  # logit transformed response
Xf <- subset(Xf_b, select = -c(lon))
Xp <- subset(Xt_b, select = -c(lon))
nf <- nrow(Xf)
np <- nrow(Xp)
p  <- ncol(Xf)

lon_groupsf <- lon_groups[-tst_idx]
lon_groupst <- lon_groups[tst_idx]

# initialize with frequentist coefficient estimates
fq_model <- lm(Yf ~ ., data=Xf)
fq_sum   <- summary(fq_model)
est      <- fq_sum$coefficients[,1]

# initialize jags inputs
data   <- list(Yf=Yf, Xf=Xf, Xp=Xp, nf=nf, np=np, p=p,n_c=n_c, lon_groupsf=lon_groupsf, lon_groupst=lon_groupst)
inits  <- list(theta = rep(est[1], n_c), alpha=est[1], beta=est[2:p])
params <- c('theta','beta','Yp','Yfs')
burn   <- 1e3
s      <- 5e4
chains <- 2
thin   <- 5

set.seed(20240501) #there is no need of alpha(common slope) in mixed effects model 
model_string <- textConnection('model{
  # Likelihood
  for(i in 1:nf){
    Yf[i] ~ dnorm(muf[i], tau)
    muf[i] <- inprod(Xf[i,], beta[]) + theta[lon_groupsf[i]]
  }
  
  # Priors
  for(j in 1:p){
    beta[j] ~ dnorm(0, 0.001)
  }
  alpha ~ dnorm(0, 0.001)
  for (k in 1:n_c) { 
    theta[k] ~ dnorm(0, 0.001)
  }
  tau ~ dgamma(0.001, 0.001)
  
  # Posterior Prediction
  for(i in 1:np){
    Yp[i] ~ dnorm(mup[i], tau)
    mup[i] <- inprod(Xp[i,], beta[]) + theta[lon_groupst[i]]
  }
  
  # Posterior Predictive Checks
  for(i in 1:nf){
    Yfs[i] ~ dnorm(muf[i], tau)
  }
}')

# MCMC sampling
model <- jags.model(model_string, data=data, n.chains=chains)
update(model, burn)
samples <- coda.samples(model, variable.names=params, n.iter=s, thin=thin)

# confirm convergence
a <- nf + np +1
b <- a + p +n_c -1
plot(samples[,a:b])
# geweke.diag(samples)
gel <- gelman.diag(samples)
ESS <- effectiveSize(samples)

# compute DIC
DIC  <- dic.samples(model, n.iter=s, thin=thin)

# summarize the posteriors
sum <- summary(samples)
theta_vector <- sapply(1:4, function(i) paste("theta[", i, "]", sep=""))
rownames(sum$statistics)[a:b] <- c(colnames(Xf), theta_vector)
rownames(sum$quantiles)[a:b]  <- c(colnames(Xf), theta_vector)

b_hat <- sum$statistics[a:b,1]
b_l   <- sum$quantiles[a:b,1]
b_u   <- sum$quantiles[a:b,5]

Yt_hat <- 1/(1+exp(-sum$statistics[(nf+1):(nf+np),1])) # expit transformed predictions/intervals
Yt_l   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),1]))
Yt_u   <- 1/(1+exp(-sum$quantiles[(nf+1):(nf+np),5]))

# compute residuals, RMSE, MAE, and test prediction coverage
res   <- Yt - Yt_hat
RMSE  <- sqrt( sum((Yt - Yt_hat)^2) / length(Yt_hat) )
MAE   <- sum(abs(Yt - Yt_hat)) / length(Yt_hat)
cover <- mean(Yt>Yt_l & Yt<Yt_u)

# goodness of fit - PPC
Yfs <- 1/(1+exp( -rbind(samples[[1]][,1:nf], samples[[2]][,1:nf]) ))
Yf <- Yf_b

D0 <- c(quantile(Yf, 0.05), quantile(Yf, 0.95), 
        quantile(Yf, 0.95)-quantile(Yf, 0.05), mean(Yf), var(Yf))
D  <- apply(Yfs, 1, quantile, 0.05)
D  <- cbind(D, apply(Yfs, 1, quantile, 0.95))
D  <- cbind(D, D[,2] - D[,1])
D  <- cbind(D, apply(Yfs, 1, mean))
D  <- cbind(D, apply(Yfs, 1, var))

pval <- rep(0,5)
for(i in 1:5){
  pval[i] <- mean(D[,i] > D0[i])
}

plot(NA, xlim=c(0,1), ylim=c(0,1300))
for(i in 1:ncol(D)){
  lines(density(D[,i]), col=i)
  abline(v=D0[i], col=i)
}


# summary of model comparison data
F_gel  <- gel$mpsrf
F_conv <- ESS[which(ESS<1e3)]
F_dic  <- DIC
F_coef <- cbind(b_hat, b_l, b_u)
F_pred <- cbind(Yt_hat, Yt_l, Yt_u)
F_comp <- c(RMSE, MAE, cover)
F_pval <- pval
#F_chi  <- c(chi_pt, mean(chi_p), min(chi_p), max(chi_p))
#F_ks   <- c(mean(ks), min(ks), max(ks))
#F_pit  <- pit
#F_res  <- res
