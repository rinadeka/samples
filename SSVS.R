library(rjags)

train_data <- read.csv('training_data.csv') 
test_data <- read.csv('testing_data.csv') 

# Calculate means and standard deviations for each feature
X_train <- subset(train_data, select = -c(Res_cover))
train_means <- sapply(X_train, mean)  
train_sds <- sapply(X_train, sd)

# Standardize training data
X_train <- as.data.frame(scale(X_train, center = train_means, scale = train_sds))
Y_train <-train_data$Res_cover  

no    <- length(Y_train)
p <- ncol(X_train)

names <- colnames(train_data)
names <- names[-11]

m <- textConnection("model{
   for(i in 1:no){
      Y_train[i]   ~ dnorm(muo[i],tau)
      muo[i] <- alpha + inprod(X_train[i,],beta[])
   }
   for(j in 1:p){
      beta[j] <- gamma[j]*delta[j]
      gamma[j] ~ dbern(0.5)
      delta[j] ~ dnorm(0,0.01)
   }
   alpha ~ dnorm(0,0.01)
   tau   ~ dgamma(0.1,0.1)
 }")

data   <- list(Y_train=Y_train,X_train=X_train,no=no, p=p)
burn   <- 10000
iters  <- 20000
chains <- 2 
model  <- jags.model(m,data = data, n.chains=chains,quiet=TRUE)
update(model, burn)
samps  <- coda.samples(model, variable.names=c("alpha","beta"), 
                       thin=2, n.iter=iters)
plot(samps)

# concatenate samples from all chains
beta    <- NULL
for(l in 1:chains){
  beta <- rbind(beta,samps[[l]])
}
beta <- beta[, 2:22]
colnames(beta) <- names

for(j in 1:p){
  hist(beta[,j],xlab=expression(beta[j]),ylab="Posterior density",
       breaks=100,main=names[j])
  Sys.sleep(5)
}

Inc_Prob <- apply(beta!=0,2,mean)
Q        <- t(apply(beta,2,quantile,c(0.05,0.5,0.95)))
out      <- cbind(Inc_Prob,Q)

round(out,2)