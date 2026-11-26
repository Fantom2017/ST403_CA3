#1
df <- with(mtcars, data.frame(y=mpg, x1=disp, x2=hp, x3=wt))

#2
nll_lm <- function(par, data){
  y <- data$y
  b0 <- par[1]
  b1 <- par[2]
  b2 <- par[3]
  b3 <- par[4]
  s <- par[5]
  y_hat <- b0 + b1*data$x1 + b2*data$x2 + b3*data$x3
  err <- y - y_hat
  llink_e <- dnorm(err, 0, s, log = TRUE)
  return(-sum(llink_e))
}

#3
init <- c(mean(df$y), 0, 0, 0, 1)
fit <- optim(init, nll_lm, data = df, hessian = TRUE, method = "L-BFGS-B", 
             lower = c(-.Machine$double.xmax, -.Machine$double.xmax, -.Machine$double.xmax, -.Machine$double.xmax, -.Machine$double.xmin), 
             upper = c(.Machine$double.xmax, .Machine$double.xmax, .Machine$double.xmax, .Machine$double.xmax, .Machine$double.xmax))



#4
#We try to minimize the negative log likelihood, as optim perform minimization, as minimizing negative log-likelihood is the equivalent of maximizing (positive) log-likelihood

#5
x <- cbind(rep(1, 32), df$x1, df$x2, df$x3)
y <- df$y
d_f <- 28
beta_LS <- function(X, y) {
  solve(crossprod(X), crossprod(X, y))
}

beta_hat <- as.numeric(beta_LS(x, y))

#6
sigmasq <- as.numeric((crossprod(y) - crossprod(y, x) %*% beta_hat - crossprod(beta_hat, crossprod(x,y)) 
                       + crossprod(beta_hat, crossprod(x)) %*% beta_hat)/d_f)
#7
#The optim estimates sigma by dividing by n=32 (length of dataset), rather than degrees of freedom df = 28 (32-4)

#8
ep1 <- sqrt(diag(solve(fit$hessian)))
round(data.frame(beta0=c(beta_hat[1], fit$par[1], ep1[1]),
                 beta1=c(beta_hat[2], fit$par[2], ep1[2]),
                 beta2=c(beta_hat[3], fit$par[3], ep1[3]),
                 beta3=c(beta_hat[4], fit$par[4], ep1[4]),
                 sigma=c(sqrt(sigmasq), fit$par[5], ep1[5]),
                 row.names=c("Matrix operations estimate", "Optim estimate", "Std. Error")), 4)
ep1[1:4]

fit2 <- lm(y ~ ., data = df)
fit2$coefficients
summary(fit2)$sigma
