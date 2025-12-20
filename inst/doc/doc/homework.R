## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  fig.align = "center",
  out.width = "100%",
  fig.width = 7,
  fig.height = 5,
  dpi = 150,
  message = FALSE,
  warning = FALSE
)

## ----start, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)

library(dplyr)
library(tidyr)
library(ggplot2)
library(GGally)
library(ggcorrplot)
library(cowplot)
library(purrr)
library(broom)
library(geepack)
library(rms)
library(nlme)
library(multcomp)
library(clubSandwich)
library(mice)
library(scales)
library(rbenchmark)
library(bootstrap)
library(DAAG)
library(boot)
library(Rcpp)
library(microbenchmark)
library(MASS)

## ----生成随机数--------------------------------------------------------------------
    N <- 500 # 样本量
    sigma <- matrix(c(1,0.5,0.5,1),nrow = 2)
    F <- function(p1, p2){
      X <- matrix(0, nrow = N, ncol = 2) 
      for(i in 1:N){
        u <- runif(1) 
        if(u < p1)
          X[i,] <- mvrnorm(1, mu = c(0,0), Sigma = sigma)
        else if(u > (p1 + p2))
          X[i,] <- mvrnorm(1, mu = c(-1,5), Sigma = 4*sigma)
        else
          X[i,] <- mvrnorm(1, mu = c(5,5), Sigma = 2.25*sigma)
      }
      return (X) 
    }
    x <- F(0.6,0.25)

## -----------------------------------------------------------------------------
n <-  10000 # 最大迭代次数

# initialization
L <- c(.5, .4, .1) 
mu <- matrix(c(1,1,2,5,-2,-2),ncol = 2, byrow = TRUE)
sigma <- diag(1, nrow = 2)
tol <- .Machine$double.eps
L.old <- L + 1
j <- 0

while((sum(abs(L - L.old)/L.old) >= tol)&(j < n)){
  L.old <- L
  f1 <- dmvnorm(x, mu[1,], sigma)
  f2 <- dmvnorm(x, mu[2,], 2.25 * sigma)
  f3 <- dmvnorm(x, mu[3,], 4 * sigma)
  py <- L[1]*f1 / (L[1]*f1 + L[2]*f2 + L[3]*f3) # 计算后验概率
  qy <- L[2]*f2 / (L[1]*f1 + L[2]*f2 + L[3]*f3) 
  ry <- L[3]*f3 / (L[1]*f1 + L[2]*f2 + L[3]*f3) 
  post_probs <- matrix(c(py,qy,ry), ncol = 3)
  
  pi1 <- sum(py) / N # update pi
  pi2 <- sum(qy) / N
  pi3 <- sum(ry) / N
  
  L <- c(pi1, pi2, pi3) # updata pis
  L <- L/sum(L)
  
  mu1 <- c(sum(py * x[,1]), sum(py * x[,2]))/sum(py) # update mu
  mu2 <- c(sum(qy * x[,1]), sum(qy * x[,2]))/sum(qy)
  mu3 <- c(sum(ry * x[,1]), sum(ry * x[,2]))/sum(ry)
  mu <- matrix(c(mu1, mu2, mu3),nrow = 3, byrow = TRUE) # update mus
  
  sigma_new <- array(dim = c(2, 2, 3))
  
  for (k in 1:3) {
  weighted_diff <- matrix(c(x[,1]-mu[k,1],x[,2]-mu[k,2]),ncol = 2)
  sigma_new[, , k] <- t(weighted_diff) %*% (post_probs[, k] * weighted_diff) / sum(post_probs[, k])
  }
  sigma <- (sigma_new[,,1] + sigma_new[,,2]/2.25 + sigma_new[,,3]/4)/3
  
  j <- j + 1
}

fit <- list(pi = L,mu = mu, sigma = sigma, iter = j)
print(fit)

## -----------------------------------------------------------------------------
y <- c()
for(i in 1:N)
  y[i] <- max(py[i],qy[i],ry[i])

## -----------------------------------------------------------------------------
assigned_labels <- apply(post_probs, 1, which.max)

# 绘制没有标签的样本散点图
df <- data.frame(x = x[, 1], y = x[, 2])
ggplot(df, aes(x, y)) + geom_point() + labs(title = "Scatter Plot (Unlabeled)")

# 绘制通过EM算法赋予标签后的样本散点图
df_labeled <- data.frame(x = x[, 1], y = x[, 2], label = factor(assigned_labels))
ggplot(df_labeled, aes(x, y, color = label)) + geom_point() + labs(title = "Scatter Plot (Labeled)")

## -----------------------------------------------------------------------------
set.seed(18)
lambda <- 6
n <- 100
X <- rep(5,n)
u <- runif(n)
n <- 6
x2 <- u^(1/n)
plot(density(x2),ylim = c(0,4))

## -----------------------------------------------------------------------------
pi  <- 3.14
x4 <- tan(pi*u-pi/2)
plot(density(x4))

## -----------------------------------------------------------------------------
alpha <- 3
eta <- 4
x6 <- (-eta*log(u))^(1/alpha)
plot(density(x6))

## -----------------------------------------------------------------------------
# Load the dataset shipped with the package
csv_path <- system.file("extdata", "macs.csv", package = "SA24204189")
stopifnot(nzchar(csv_path))

dat <- read.csv(csv_path, header = TRUE, sep = ",")
data <- dplyr::select(dat,-1)
data$year <- (as.numeric(data$months)-1)%/%12+1

## -----------------------------------------------------------------------------
data %>% distinct(id,.keep_all = TRUE) -> data_unique
summary(data_unique[,"vload0"],na.rm = TRUE)
low <- sum(data_unique[,"vload0"]<15000,
           na.rm = TRUE)
medium <- sum((data_unique[,"vload0"]<46000)&(data_unique[,"vload0"]>=15000),
              na.rm = TRUE)
high <- sum(data_unique[,"vload0"]>=46000,na.rm = TRUE)
plot(density(data_unique$vload0 %>% na.omit()), main = "KDE of baseline viral load")

## -----------------------------------------------------------------------------
cat(low,"individuals have low baseline viral load.\n")
cat(medium,"individuals have medium baseline viral load.\n")
cat(high,"individuals have high baseline viral load.\n")

## -----------------------------------------------------------------------------
data_low <- data %>% filter(vload0 < 15000)
data_medium <- data %>% filter(vload0 %in% 15000:46000)
data_high <- data %>% filter(vload0 >=46000)
month <- sort(unique(data[which(!(is.na(data[,"vload0"]))),"months"],na.rm = T))

cd4_low <- NULL
for(i in 1:48){
  data_low %>% filter(months == i) -> data_month
  cd4_low[i] <- round(mean(data_month$cd4,na.rm = TRUE),2)
}
cd4_medium <- NULL
for(i in 1:48){
  data_medium %>% filter(months == i) -> data_month
  cd4_medium[i] <- round(mean(data_month$cd4,na.rm = TRUE),2)
}
cd4_high <- NULL
for(i in 1:48){
  data_high %>% filter(months == i) -> data_month
  cd4_high[i] <- round(mean(data_month$cd4,na.rm = TRUE),2)
}
CD4 <- data.frame(rbind(cbind(1:48,cd4_low,"low"),
                        cbind(1:48,cd4_high,"high"),
                        cbind(1:48,cd4_medium,"medium")))
colnames(CD4) <- c("month","cd4","category")
CD4$cd4 <- as.numeric(CD4$cd4);CD4$month <- as.numeric(CD4$month)
CD4.1 <- CD4 %>% filter(!(is.nan(cd4)))

## -----------------------------------------------------------------------------
CD4.1 %>%
ggplot(aes(x=month, y=cd4, group=category, col=category)) + 
  geom_line(aes(linetype=category)) +
  geom_point() +
  xlab("Month") + ylab("CD4 counts") + 
  ggtitle("Average CD4 counts change over time for different categories") +
  theme_classic(base_size = 14) +
  scale_x_continuous(breaks = seq(3,48,3))

## -----------------------------------------------------------------------------
cat(sum(is.na(data_unique$vload0)),"baseline viral load are missing.\n")
cat(sum(is.na(data$cd4)),"CD4+ counts are missing.")

## -----------------------------------------------------------------------------
    table(data$months[which(is.na(data$cd4))])

## ----start2, include=FALSE----------------------------------------------------
library(scales)
knitr::opts_chunk$set(echo = TRUE)
# 设置R的图形输出字体为系统默认的中文字体


## -----------------------------------------------------------------------------
RL<-function(sigma){#Rayleigh分布的产生函数
  n<-1000
  u<-runif(n)
  x<-sqrt(-2*sigma^2*log(1-u))
  return(x)
}

## -----------------------------------------------------------------------------
sig<-1
hist(RL(sig),prob=TRUE,xlab = "x",main = "Rayleigh(1)",ylim=c(0,0.7))
y<-seq(0,10,0.01)
lines(y,(y/sig^2)*exp(-(y^2)/(2*sig^2)))

## -----------------------------------------------------------------------------
sig<-2
hist(RL(sig),prob=TRUE,xlab = "x",main = "Rayleigh(2)")
y<-seq(0,10,0.01)
lines(y,(y/sig^2)*exp(-(y^2)/(2*sig^2)))

## -----------------------------------------------------------------------------
sig<-4
hist(RL(sig),prob=TRUE,xlab = "x",main = "Rayleigh(4)",ylim = c(0,0.18))
y<-seq(0,15,0.01)
lines(y,(y/sig^2)*exp(-(y^2)/(2*sig^2)))

## ----inverse_transform--------------------------------------------------------
# 定义概率质量函数
x_values <- 0:4
pmf <- c(0.1, 0.2, 0.2, 0.2, 0.3)

# 计算累积分布函数
cdf <- cumsum(pmf)
print("累积分布函数：")
data.frame(x = x_values, pmf = pmf, cdf = cdf)

# 使用逆变换方法生成样本
n <- 1000
u <- runif(n)  # 生成1000个均匀分布随机数

# 逆变换
sample_inverse <- numeric(n)
for(i in 1:n) {
  sample_inverse[i] <- x_values[which(u[i] <= cdf)[1]]
}

# 计算相对频率
freq_table <- table(sample_inverse) / n
theoretical_prob <- pmf

# 构建比较表
comparison_df <- data.frame(
  x = x_values,
  理论概率 = theoretical_prob,
  经验频率 = as.numeric(freq_table),
  差异 = as.numeric(freq_table) - theoretical_prob
)

print("经验频率与理论概率比较：")
print(comparison_df)

par(family = "STHeiti")
# 可视化比较
barplot(rbind(theoretical_prob, as.numeric(freq_table)), 
        beside = TRUE,
        names.arg = x_values,
        col = c("lightblue", "lightcoral"),
        legend.text = c("理论概率", "经验频率"),
        main = "理论概率 vs 经验频率",
        xlab = "X 的取值",
        ylab = "概率/频率")

## ----beta_acceptance_rejection------------------------------------------------
# 接受-拒绝方法生成Beta(a,b)分布
rbeta_ar <- function(n, a, b) {
  # Beta分布的密度函数（不包括归一化常数）
  # f(x) ∝ x^(a-1) * (1-x)^(b-1)
  
  # 找到f(x)的最大值（用于确定常数c）
  # 对于Beta(a,b)，最大值在 x = (a-1)/(a+b-2) 处（当a,b > 1时）
  if(a > 1 && b > 1) {
    mode_x <- (a - 1) / (a + b - 2)
  } else {
    mode_x <- 0.5  # 简化处理
  }
  
  # 计算常数c（使用Beta分布的最大密度值）
  c <- dbeta(mode_x, a, b)
  
  # 提议分布为U(0,1)，其密度为1
  # 因此 c * g(x) = c * 1 = c
  
  samples <- numeric(n)
  accepted <- 0
  total_attempts <- 0
  
  while(accepted < n) {
    # 从提议分布生成候选值
    x <- runif(1)
    
    # 从U(0,1)生成用于接受/拒绝的随机数
    u <- runif(1)
    
    # 计算接受概率
    acceptance_prob <- dbeta(x, a, b) / c
    
    total_attempts <- total_attempts + 1
    
    # 接受-拒绝判断
    if(u <= acceptance_prob) {
      accepted <- accepted + 1
      samples[accepted] <- x
    }
  }
  
  # 打印接受率
  cat("接受率：", accepted / total_attempts, "\n")
  
  return(samples)
}

# 生成Beta(3,2)分布的样本
n <- 1000
beta_samples <- rbeta_ar(n, a = 3, b = 2)

par(family = "STHeiti")
# 绘制直方图并叠加理论密度
hist(beta_samples, 
     breaks = 30, 
     freq = FALSE,
     col = "lightblue",
     border = "white",
     main = "Beta(3,2) 分布：样本直方图 vs 理论密度",
     xlab = "x",
     ylab = "密度")

# 叠加理论密度曲线
x_seq <- seq(0, 1, length.out = 200)
theoretical_density <- dbeta(x_seq, shape1 = 3, shape2 = 2)
lines(x_seq, theoretical_density, 
      col = "red", 
      lwd = 2)

legend("topleft", 
       legend = c("样本直方图", "理论密度"),
       fill = c("lightblue", NA),
       border = c("white", NA),
       lty = c(NA, 1),
       lwd = c(NA, 2),
       col = c(NA, "red"))

## -----------------------------------------------------------------------------
set.seed(1234)
N<-1000
p1<-0.75
x1<-rnorm(N,0,1)
x2<-rnorm(N,3,1)
M<-matrix(0,N,2)
for (i in 1:N) {
  M[i,sample(x=c(1,2),size = 1,prob = c(p1,1-p1))]<-1
}
x0<-x1*M[,1]+x2*M[,2]#产生混合正态分布随机数
hist(x0,prob=TRUE,ylim =c(0,0.3),main = "p1=0.75")
y<-seq(-4,6,0.01)
lines(y,p1/sqrt(2*pi)*exp(-y^2/2)+(1-p1)/sqrt(1*pi)*exp(-(y-3)^2/2))

## -----------------------------------------------------------------------------
set.seed(1234)
N<-1000
p1<-0.5
x1<-rnorm(N,0,1)
x2<-rnorm(N,3,1)
M<-matrix(0,N,2)
for (i in 1:N) {
  M[i,sample(x=c(1,2),size = 1,prob = c(p1,1-p1))]<-1
}
x0<-x1*M[,1]+x2*M[,2]#产生混合正态分布随机数
hist(x0,prob=TRUE,ylim =c(0,0.3),main = "p1=0.5")
y<-seq(-4,6,0.01)
lines(y,p1/sqrt(2*pi)*exp(-y^2/2)+(1-p1)/sqrt(1*pi)*exp(-(y-3)^2/2))

## -----------------------------------------------------------------------------
set.seed(1234)
N<-1000
p1<-0.25
x1<-rnorm(N,0,1)
x2<-rnorm(N,3,1)
M<-matrix(0,N,2)
for (i in 1:N) {
  M[i,sample(x=c(1,2),size = 1,prob = c(p1,1-p1))]<-1
}
x0<-x1*M[,1]+x2*M[,2]#产生混合正态分布随机数
hist(x0,prob=TRUE,ylim =c(0,0.5),main = "p1=0.25")
y<-seq(-4,6,0.01)
lines(y,p1/sqrt(2*pi)*exp(-y^2/2)+(1-p1)/sqrt(1*pi)*exp(-(y-3)^2/2))

## ----exp_gamma_mixture--------------------------------------------------------
# 设置参数
n <- 1000
r <- 4
beta <- 2

# 第一步：从Gamma(r, beta)生成率参数λ
# 注意：R中rgamma使用shape和rate参数
lambda <- rgamma(n, shape = r, rate = beta)

# 第二步：给定λ，从Exp(λ)生成Y
# rexp使用rate参数（即λ）
y_mixture <- rexp(n, rate = lambda)

# 查看样本统计量
cat("样本均值：", mean(y_mixture), "\n")
cat("样本方差：", var(y_mixture), "\n")
cat("样本中位数：", median(y_mixture), "\n")

par(family = "STHeiti")
# 绘制直方图
hist(y_mixture, 
     breaks = 50,
     freq = FALSE,
     col = "lightblue",
     border = "white",
     main = "指数-伽马混合分布样本",
     xlab = "Y",
     ylab = "密度")

# 添加平滑密度曲线
lines(density(y_mixture), col = "red", lwd = 2)

## ----theoretical_comparison---------------------------------------------------
# 计算理论均值（当r>1时）
theoretical_mean <- beta / (r - 1)
cat("理论均值：", theoretical_mean, "\n")
cat("样本均值：", mean(y_mixture), "\n")
cat("差异：", abs(mean(y_mixture) - theoretical_mean), "\n")

## ----visualization------------------------------------------------------------
# 绘制更详细的分析图
par(mfrow = c(2, 2))

par(family = "STHeiti")
# 1. Y的直方图
hist(y_mixture, breaks = 50, freq = FALSE, col = "lightblue",
     main = "Y的分布", xlab = "Y", ylab = "密度")
lines(density(y_mixture), col = "red", lwd = 2)

# 2. λ的直方图
hist(lambda, breaks = 30, freq = FALSE, col = "lightgreen",
     main = "率参数Λ的分布 (Gamma(4,2))", xlab = "λ", ylab = "密度")
curve(dgamma(x, shape = r, rate = beta), add = TRUE, col = "blue", lwd = 2)


# 3. Y的QQ图
qqnorm(y_mixture, main = "Y的正态Q-Q图")
qqline(y_mixture, col = "red")

# 4. Y的累积分布
plot(ecdf(y_mixture), main = "Y的经验累积分布函数",
     xlab = "Y", ylab = "累积概率")

par(mfrow = c(1, 1))

## ----start3, include=FALSE----------------------------------------------------
library(rbenchmark)
knitr::opts_chunk$set(echo = TRUE)
set.seed(1234)

## -----------------------------------------------------------------------------
set.seed(2025)

mc_beta_cdf <- function(x, m = 1e5){
  mean(rbeta(m, 3, 3) <= x)
}

xs <- seq(0.1, 0.9, by = 0.1)
mc  <- sapply(xs, mc_beta_cdf, m = 1e5)
pb  <- pbeta(xs, 3, 3)
se  <- sqrt(mc*(1 - mc)/1e5)
out <- data.frame(x = xs, MC = mc, SE = se, pbeta = pb, Diff = mc - pb)
print(out, digits = 6)

## -----------------------------------------------------------------------------
ns <- 10^4 * c(1,2,4,6,8)

bench_one <- function(n, reps = 1000){
  x <- sample.int(n)
  b <- benchmark(sort(sample.int(n)),
                 replications = reps, columns = c("elapsed"))
  b$elapsed / reps  # 每次的平均秒数
}

a <- sapply(ns, bench_one)  # 平均耗时
t <- ns * log(ns)

df <- data.frame(n = ns, t = t, a = a)
fit <- lm(a ~ t, data = df)

print(df)
print(summary(fit))

plot(df$t, df$a, pch = 19, xlab = "t_n = n log n", ylab = "a_n (seconds)")
abline(fit, lwd = 2)

## ----start4, include=FALSE----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)
library(ggplot2)

## -----------------------------------------------------------------------------
## 6.15 ------------------------------------------------------------
set.seed(1)
n  <- 10000
K  <- 5
m  <- n / K
exp1 <- exp(-1)

## ----- 普通 IS（f3）-----
rinv_trunc_exp01 <- function(n){
  # 采样：X ~ density ∝ e^{-x} on (0,1)
  u <- runif(n)
  -log(1 - u*(1 - exp1))
}
x  <- rinv_trunc_exp01(n)
w  <- (1 - exp1) / (1 + x^2)
I_is  <- mean(w)
se_is <- sd(w)/sqrt(n)

## ----- 分层 IS -----
# 层概率 p_j under f3
p_j <- sapply(0:4, function(j){
  a <- j/5; b <- (j+1)/5
  (exp(-a) - exp(-b)) / (1 - exp1)
})
# 层内抽样（f3 的条件分布）：F(x|a,b)= (e^{-a}-e^{-x})/(e^{-a}-e^{-b})
r_trunc_exp_ab <- function(m, a, b){
  u <- runif(m)
  -log( exp(-a) - u*(exp(-a) - exp(-b)) )
}

means_j <- numeric(K)
vars_j  <- numeric(K)
for(j in 0:4){
  a <- j/5; b <- (j+1)/5
  xj <- r_trunc_exp_ab(m, a, b)
  yj <- (1 - exp1)/(1 + xj^2)
  means_j[j+1] <- mean(yj)
  vars_j[j+1]  <- var(yj)
}
I_strat <- sum(p_j * means_j)
# 分层方差估计：sum p_j^2 * s_j^2 / m
se_strat <- sqrt( sum( (p_j^2) * (vars_j/m) ) )

cat(sprintf("普通IS:    I=%.6f, SE=%.6f\n", I_is, se_is))
cat(sprintf("分层IS:    I=%.6f, SE=%.6f\n", I_strat, se_strat))
cat(sprintf("方差缩减倍数 ≈ (SE_IS/SE_STRAT)^2 = %.1f\n", (se_is/se_strat)^2))

## -----------------------------------------------------------------------------
## 7.3 ------------------------------------------------------------
set.seed(2)

t_power_curve <- function(n, m=2000){
  mu0 <- 500; sigma <- 100
  mus <- seq(450, 650, by=10)
  power <- numeric(length(mus))
  for(i in seq_along(mus)){
    mu1 <- mus[i]
    p <- replicate(m, {
      x <- rnorm(n, mean=mu1, sd=sigma)
      t.test(x, alternative="greater", mu=mu0)$p.value
    })
    power[i] <- mean(p <= 0.05)
  }
  data.frame(n=factor(n), mu=mus, power=power)
}

ns <- c(10,20,30,40,50)
df <- do.call(rbind, lapply(ns, t_power_curve))

ggplot(df, aes(x=mu, y=power, color=n)) +
  geom_line(size=1) +
  geom_vline(xintercept=500, linetype=2) +
  scale_y_continuous(limits=c(0,1)) +
  labs(x=expression(mu), y="Empirical power", color="n",
       title="Power curves for one-sided t-test (alpha=0.05)") +
  theme_minimal(base_size = 12)

## -----------------------------------------------------------------------------
## 7.6 ------------------------------------------------------------
set.seed(3)

coverage_t_interval <- function(m=100000, n=20){
  mu <- 2
  tcrit <- qt(0.975, df=n-1)
  ok <- replicate(m, {
    x  <- rchisq(n, df=2)
    xb <- mean(x); s <- sd(x)
    (abs(xb - mu) <= tcrit * s / sqrt(n))
  })
  mean(ok)
}

cov_hat <- coverage_t_interval()
cat(sprintf("t-区间在 χ^2(2)（n=20）下的覆盖率估计：%.3f\n", cov_hat))

## -----------------------------------------------------------------------------
## 7.A ------------------------------------------------------------
set.seed(4)

type1_t_test <- function(dist, m=100000, n=20){
  mu0 <- switch(dist,
                "chi2_1" = 1.0,
                "unif_0_2" = 1.0,
                "exp_1" = 1.0)
  rej <- replicate(m, {
    x <- switch(dist,
                "chi2_1"   = rchisq(n, df=1),
                "unif_0_2" = runif(n, 0, 2),
                "exp_1"    = rexp(n, rate=1))
    t.test(x, mu=mu0, alternative="two.sided")$p.value <= 0.05
  })
  mean(rej)
}

r_chi2  <- type1_t_test("chi2_1")
r_unif  <- type1_t_test("unif_0_2")
r_exp   <- type1_t_test("exp_1")

cat(sprintf("Type I error  χ^2(1):   %.3f\n", r_chi2))
cat(sprintf("Type I error  U(0,2):   %.3f\n", r_unif))
cat(sprintf("Type I error  Exp(1):   %.3f\n", r_exp))

## ----include=FALSE------------------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)
library(bootstrap)

## ----echo=FALSE---------------------------------------------------------------
set.seed(20251026)

one_rep <- function(N=1000, m0=950, alpha=0.1){
  # 生成 p 值
  p_null <- runif(m0)
  p_alt  <- rbeta(N - m0, 0.1, 1)
  p <- c(p_null, p_alt)
  is_alt <- c(rep(FALSE, m0), rep(TRUE, N - m0))

  # Bonferroni
  thr_bonf <- alpha / N
  rej_bonf <- p <= thr_bonf
  V <- sum(rej_bonf & !is_alt)     # 假阳性个数
  R <- sum(rej_bonf)               # 总拒绝
  S <- sum(rej_bonf &  is_alt)     # 真阳性个数
  FWER_bonf <- as.numeric(V > 0)
  FDR_bonf  <- ifelse(R > 0, V/R, 0)
  TPR_bonf  <- S/sum(is_alt)

  # BH
  p_adj_bh <- p.adjust(p, method = "BH")
  rej_bh   <- p_adj_bh <= alpha
  V <- sum(rej_bh & !is_alt)
  R <- sum(rej_bh)
  S <- sum(rej_bh &  is_alt)
  FWER_bh <- as.numeric(V > 0)   # BH 不直接控制 FWER，这里照样计算
  FDR_bh  <- ifelse(R > 0, V/R, 0)
  TPR_bh  <- S/sum(is_alt)

  c(FWER_Bonf=FWER_bonf, FDR_Bonf=FDR_bonf, TPR_Bonf=TPR_bonf,
    FWER_BH=FWER_bh,     FDR_BH=FDR_bh,     TPR_BH=TPR_bh)
}

M <- 10000
mat <- replicate(M, one_rep())
res <- rowMeans(mat)

# 输出 3x2 表
tab <- matrix(c(res["FWER_Bonf"],res["FDR_Bonf"],res["TPR_Bonf"],
                res["FWER_BH"],  res["FDR_BH"],  res["TPR_BH"]),
              nrow=3, byrow=FALSE,
              dimnames=list(c("FWER","FDR","TPR"),
                            c("Bonferroni correction", "B-H correction")))
round(tab, 4)


## -----------------------------------------------------------------------------
# 数据
x <- c(3,5,7,18,43,85,91,98,100,130,230,487)

# MLE
lambda_hat <- 1/mean(x)

# 非参数bootstrap
set.seed(42)
B <- 200000
n <- length(x)
lam_boot <- replicate(B, { 1/mean(sample(x, n, replace = TRUE)) })

bias_boot <- mean(lam_boot) - lambda_hat
se_boot   <- sd(lam_boot)
ci_perc   <- quantile(lam_boot, c(0.025, 0.975))

list(lambda_hat=lambda_hat,
     bias_boot=bias_boot,
     se_boot=se_boot,
     ci_perc=ci_perc)


## -----------------------------------------------------------------------------
data(scor)

theta_hat <- {
  ev <- eigen(cov(scor), symmetric = TRUE, only.values = TRUE)$values
  ev[1] / sum(ev)
}

set.seed(2)
B <- 20000
n <- nrow(scor)
theta_boot <- replicate(B, {
  d <- scor[sample.int(n, n, replace = TRUE), ]
  ev <- eigen(cov(d), symmetric = TRUE, only.values = TRUE)$values
  ev[1] / sum(ev)
})

bias  <- mean(theta_boot) - theta_hat
se    <- sd(theta_boot)
ci    <- quantile(theta_boot, c(0.025, 0.975))

list(theta_hat = theta_hat, bias_boot = bias, se_boot = se, ci_perc = ci)


## ----include=FALSE------------------------------------------------------------
library(bootstrap)
library(DAAG)
library(scales)
knitr::opts_chunk$set(echo = TRUE)
# 设置R的图形输出字体为系统默认的中文字体


## -----------------------------------------------------------------------------
data(scor)

# 点估计（与 8.7 一致）
theta_hat <- {
  ev <- eigen(cov(scor), symmetric = TRUE, only.values = TRUE)$values
  ev[1] / sum(ev)
}

# delete-1 jackknife
n <- nrow(scor)
theta_loo <- sapply(1:n, function(i){
  d <- scor[-i, , drop = FALSE]
  ev <- eigen(cov(d), symmetric = TRUE, only.values = TRUE)$values
  ev[1] / sum(ev)
})
theta_bar <- mean(theta_loo)

bias_jack <- (n - 1) * (theta_bar - theta_hat)
se_jack   <- sqrt( (n - 1) / n * sum( (theta_loo - theta_bar)^2 ) )

list(theta_hat = theta_hat,
     bias_jack = bias_jack,
     se_jack   = se_jack)


## -----------------------------------------------------------------------------
data("ironslag", package = "DAAG")
dat <- ironslag
n <- nrow(dat)

# 四个模型的“拟合 + 预测y”的包装器（与 Example 8.17 完全一致的变换）
predict_m1 <- function(train, test){
  fit <- lm(magnetic ~ chemical, data = train)
  as.numeric(predict(fit, newdata = test))
}
predict_m2 <- function(train, test){
  fit <- lm(magnetic ~ chemical + I(chemical^2), data = train)
  as.numeric(predict(fit, newdata = test))
}
predict_m3 <- function(train, test){
  fit <- lm(log(magnetic) ~ chemical, data = train)
  yhat_log <- predict(fit, newdata = test)
  as.numeric(exp(yhat_log))  # 反变换回 y
}
predict_m4 <- function(train, test){
  fit <- lm(log(magnetic) ~ log(chemical), data = train)
  yhat_log <- predict(fit, newdata = test)
  as.numeric(exp(yhat_log))
}

# 留二交叉验证主函数（默认 MSE）
l2ocv_mse <- function(dat, pred_fun){
  pairs <- combn(nrow(dat), 2)  # 所有两两组合
  errs <- numeric(ncol(pairs))
  y <- dat$magnetic
  for(k in seq_len(ncol(pairs))){
    test_idx <- pairs[, k]
    train <- dat[-test_idx, , drop = FALSE]
    test  <- dat[ test_idx, , drop = FALSE]
    yhat  <- pred_fun(train, test)
    errs[k] <- mean( (y[test_idx] - yhat)^2 )
  }
  mean(errs)
}

set.seed(1)
mse_l2 <- c(
  linear     = l2ocv_mse(dat, predict_m1),
  quadratic  = l2ocv_mse(dat, predict_m2),
  log_y      = l2ocv_mse(dat, predict_m3),
  log_log    = l2ocv_mse(dat, predict_m4)
)

print(round(mse_l2, 4))
which.min(mse_l2)  # L2O-CV下的优选模型

## -----------------------------------------------------------------------------
boot_ci_mean <- function(x, B = 2000, alpha = 0.05){
  n <- length(x)
  idx <- matrix(sample.int(n, n*B, replace = TRUE), nrow = B)
  xb  <- rowMeans(matrix(x[idx], nrow = B))
  seB <- sd(xb)
  xbar <- mean(x)
  z <- qnorm(1 - alpha/2)

  ci_norm <- c(xbar - z*seB, xbar + z*seB)
  ci_perc <- quantile(xb, c(alpha/2, 1 - alpha/2), names = FALSE)
  ci_basic <- c(2*xbar - ci_perc[2], 2*xbar - ci_perc[1])
  list(norm = ci_norm, basic = ci_basic, perc = ci_perc)
}

sim_boot_cover <- function(M = 5000, n = 20, mu = 0, sigma = 1,
                           B = 2000, alpha = 0.05, seed = 20251030) {
  set.seed(seed)
  count <- matrix(0, nrow = 3, ncol = 3,
                  dimnames = list(c("Coverage","Miss.Left","Miss.Right"),
                                  c("Normal","Basic","Percentile")))
  for (m in 1:M) {
    x <- rnorm(n, mu, sigma)
    ci <- boot_ci_mean(x, B = B, alpha = alpha)
    for (j in 1:3) {
      L <- ci[[j]][1]; U <- ci[[j]][2]
      if (mu >= L && mu <= U) count["Coverage", j]   <- count["Coverage", j] + 1
      else if (mu < L)        count["Miss.Left", j]  <- count["Miss.Left", j] + 1
      else                    count["Miss.Right", j] <- count["Miss.Right", j] + 1
    }
  }
  round(count / M, 4)
}

tab <- sim_boot_cover(M = 5000, n = 20, B = 2000)
tab

## -----------------------------------------------------------------------------
set.seed(20251030)

# 单次：给定样本 x，做 B 次 bootstrap，返回 bias 与 SE 的估计
boot_bias_se <- function(x, B = 1000){
  n <- length(x)
  xb <- replicate(B, mean(sample(x, n, replace = TRUE)))
  lam_boot <- 1/xb
  lam_hat  <- 1/mean(x)
  c(bias = mean(lam_boot) - lam_hat,
    se   = sd(lam_boot))
}

# 外层仿真：重复 m 次；返回 bootstrap 偏差与 SE 的“平均估计”
sim_once <- function(lambda = 2, n = 10, B = 1000, m = 1000){
  bias_b <- se_b <- lamhats <- numeric(m)
  for(i in 1:m){
    x <- rexp(n, rate = lambda)     # 从 Exp(lambda) 抽样
    lamhats[i] <- 1/mean(x)
    bs <- boot_bias_se(x, B = B)
    bias_b[i] <- bs["bias"]
    se_b[i]   <- bs["se"]
  }
  c(mean_boot_bias = mean(bias_b),
    mean_boot_se   = mean(se_b),
    mean_lamhat    = mean(lamhats),
    sd_lamhat      = sd(lamhats))
}

# 跑 n = 5, 10, 20
lambda <- 2
ns <- c(5, 10, 20)
out <- t(sapply(ns, function(n){
  th_bias <- lambda/(n-1)
  th_se   <- lambda*n/((n-1)*sqrt(n-2))
  est <- sim_once(lambda = lambda, n = n, B = 1000, m = 1000)
  c(theoretical_bias = th_bias,
    theoretical_se   = th_se,
    est)
}))
round(out, 4)

## -----------------------------------------------------------------------------
cvm_twosample <- function(x, y, R = 9999, seed = 1) {
  set.seed(seed)
  n <- length(x); m <- length(y); N <- n + m
  z <- c(x, y)

  # 合并后一次性计算秩（允许 ties，用平均秩）
  r_all <- rank(z, ties.method = "average")

  # 原始分组的秩：用索引拿到两组的秩，避免 setdiff 丢失重复秩
  idx_x <- seq_len(n)
  idx_y <- (n + 1):N
  Rx <- r_all[idx_x]
  Ry <- r_all[idx_y]

  # 教材式(10.14)：U 由各自排序后的秩与 1:n / 1:m 的偏差平方和组成
  U  <- sum((sort(Rx) - seq_len(n))^2) +
        sum((sort(Ry) - seq_len(m))^2)
  W0 <- U / (n * m * N) - (4 * n * m - 1) / (6 * N)

  # ----- 置换分布 -----
  W_perm <- numeric(R)
  inds   <- seq_len(N)
  for (b in seq_len(R)) {
    k      <- sample(inds, size = n, replace = FALSE)  # 置换后的“第一组”索引
    k_comp <- inds[-k]                                 # 补集索引 = “第二组”
    Rx_b   <- r_all[k]                                 # 直接按索引取秩（不去重）
    Ry_b   <- r_all[k_comp]

    U_b    <- sum((sort(Rx_b) - seq_len(n))^2) +
              sum((sort(Ry_b) - seq_len(m))^2)
    W_perm[b] <- U_b / (n * m * N) - (4 * n * m - 1) / (6 * N)
  }

  pval <- mean(W_perm >= W0)
  list(stat = W0, p.value = pval)
}

## -------------------------------
## chickwts 的 soybean vs linseed
## -------------------------------
data(chickwts)
x <- sort(chickwts$weight[chickwts$feed == "soybean"])
y <- sort(chickwts$weight[chickwts$feed == "linseed"])

res_cvm <- cvm_twosample(x, y, R = 4999, seed = 2025)
res_cvm$stat      # CvM 统计量 W^2
res_cvm$p.value   # 置换 p 值

## -----------------------------------------------------------------------------
count5_stat <- function(x, y) {
  x <- x - mean(x)
  y <- y - mean(y)
  cx <- sum(x < min(y) | x > max(y))
  cy <- sum(y < min(x) | y > max(x))
  max(cx, cy)
}

count5_permtest <- function(x, y, R = 9999, seed = 1) {
  set.seed(seed)
  n <- length(x); m <- length(y)
  C0 <- count5_stat(x, y)
  z <- c(x - mean(x), y - mean(y))
  N <- n + m
  Cb <- numeric(R)
  for (b in 1:R) {
    k <- sample(1:N, size = n, replace = FALSE)
    x_b <- z[k]; y_b <- z[-k]
    Cb[b] <- count5_stat(x_b, y_b)
  }
  pval <- mean(Cb >= C0)
  list(stat = C0, p.value = pval)
}

## -------------------------------------------
## 复现 Example 7.15，但用置换法评估 I 类错误
## -------------------------------------------
set.seed(2025)

# 场景 A：n1=20, n2=30
n1 <- 20; n2 <- 30
m  <- 2000  # 重复次数
alpha <- 0.05
rejA <- replicate(m, {
  x <- rnorm(n1, 0, 1)
  y <- rnorm(n2, 0, 1)
  p <- count5_permtest(x, y, R = 1999)$p.value
  p < alpha
})
mean(rejA)  # 经验型 I 类错误率

# 场景 B：n1=20, n2=50
n1 <- 20; n2 <- 50
rejB <- replicate(m, {
  x <- rnorm(n1, 0, 1)
  y <- rnorm(n2, 0, 1)
  p <- count5_permtest(x, y, R = 1999)$p.value
  p < alpha
})
mean(rejB)  # 经验型 I 类错误率

## ----include=FALSE------------------------------------------------------------
library(scales)
knitr::opts_chunk$set(echo = TRUE)
# 设置R的图形输出字体为系统默认的中文字体


## -----------------------------------------------------------------------------
# logistic_alpha 函数：

# 给定 N, b1, b2, b3, f0，数值求解使得 mean(p) - f0 = 0 的 alpha

logistic_alpha <- function(N, b1, b2, b3, f0, seed = 12345) {
set.seed(seed)   # 固定随机种子，保证可重复

# 生成自变量样本

x1 <- rpois(N, lambda = 1)        # X1 ~ Poisson(1)
x2 <- rexp(N, rate = 1)           # X2 ~ Exp(1)
x3 <- rbinom(N, size = 1, prob = 0.5)  # X3 ~ Bernoulli(0.5)

# 定义方程 g(alpha) = mean(p(alpha)) - f0

g <- function(alpha) {
eta <- alpha + b1 * x1 + b2 * x2 + b3 * x3
p   <- 1 / (1 + exp(-eta))      # logistic 函数
mean(p) - f0
}

# 用 uniroot 在较大的区间内搜索根

# 这里取 [-30, 30]，实际可视情况调整

sol <- uniroot(g, interval = c(-30, 30))

return(sol$root)
}

# 测试一下单个参数

logistic_alpha(N = 1e5, b1 = 1, b2 = 1, b3 = -1, f0 = 0.1)

N  <- 1e6
b1 <- 1
b2 <- 1
b3 <- -1
f0_vec <- c(0.1, 0.01, 0.001, 0.0001)

alpha_vec <- sapply(f0_vec, function(f0)
logistic_alpha(N = N, b1 = b1, b2 = b2, b3 = b3, f0 = f0))

result_tab <- data.frame(
f0    = f0_vec,
alpha = alpha_vec
)

result_tab

neg_log_f0 <- -log(f0_vec)

par(family = "STHeiti")

plot(neg_log_f0, alpha_vec,
xlab = "-log(f0)",
ylab = expression(alpha),
main = expression(paste("-log(f[0])"," 与 ",alpha," 的关系")),
pch = 19)
lines(neg_log_f0, alpha_vec)


## -----------------------------------------------------------------------------
# Laplace 密度（未标准化也能用）
d_laplace_unnorm <- function(x) {
  0.5 * exp(-abs(x))
}

# Random Walk Metropolis（修正 for(i in 2) → for(i in 2:n)）
rw_metropolis_laplace <- function(start, n, sigma) {
  x <- numeric(n)
  x[1] <- start
  accept <- 0

  for (i in 2:n) {
    proposal <- rnorm(1, x[i-1], sigma)

    alpha <- d_laplace_unnorm(proposal) / d_laplace_unnorm(x[i-1])

    if (runif(1) < min(1, alpha)) {
      x[i] <- proposal
      accept <- accept + 1
    } else {
      x[i] <- x[i-1]
    }
  }
  list(chain = x, acc_rate = accept/(n-1))
}

## -----------------------------------------------------------------------------
set.seed(123)
n_iter <- 5000
sigma_vec <- c(0.1, 1, 5)

chains <- list()
acc_rates <- c()

for (s in sigma_vec) {
  res <- rw_metropolis_laplace(0, n_iter, s)
  chains[[as.character(s)]] <- res$chain
  acc_rates <- c(acc_rates, res$acc_rate)
}

acc_rates

## -----------------------------------------------------------------------------
gelman_rhat <- function(chains_mat) {
  m <- nrow(chains_mat)
  n <- ncol(chains_mat)

  chain_means <- rowMeans(chains_mat)
  overall_mean <- mean(chain_means)

  B <- n/(m-1) * sum((chain_means - overall_mean)^2)
  W <- mean(apply(chains_mat, 1, var))
  var_hat <- ((n-1)/n)*W + B/n

  sqrt(var_hat / W)
}


## -----------------------------------------------------------------------------
set.seed(123)

m <- 4
block <- 1000
max_blocks <- 10
sigma <- 1

starts <- c(-5, 0, 5, 10)
chains <- vector("list", m)

for (i in 1:m) chains[[i]] <- numeric(0)

for (b in 1:max_blocks) {
  for (i in 1:m) {
    start_i <- if (length(chains[[i]])==0)
      starts[i] else tail(chains[[i]], 1)

    res <- rw_metropolis_laplace(start_i, block+1, sigma)
    chains[[i]] <- c(chains[[i]], res$chain[-1])
  }

  # 组成矩阵
  mat <- t(sapply(chains, identity))
  burn <- floor(0.2*ncol(mat))
  if (burn>1) mat <- mat[, -(1:burn), drop=FALSE]

  Rhat <- gelman_rhat(mat)
  cat("迭代", b*block, "步后, R-hat =", Rhat, "\n")

  if (Rhat < 1.2) {
    cat("==> 收敛（R-hat < 1.2）\n")
    break
  }
}

## -----------------------------------------------------------------------------
gibbs_bivariate <- function(a, b, n, n_iter, x0=0, y0=0.5) {
  x <- integer(n_iter)
  y <- numeric(n_iter)
  x[1] <- x0
  y[1] <- y0

  for (t in 2:n_iter) {
    x[t] <- rbinom(1, n, y[t-1])
    y[t] <- rbeta(1, x[t] + a, n - x[t] + b)
  }
  list(x=x, y=y)
}

## -----------------------------------------------------------------------------
set.seed(123)
a <- 2; b <- 2; n <- 10

m <- 4
chains_y <- vector("list", m)
starts <- c(0.1, 0.5, 0.9, 0.2)
for (i in 1:m) chains_y[[i]] <- numeric(0)

block <- 1000
max_blocks <- 10

for (k in 1:max_blocks) {
  for (i in 1:m) {
    y0 <- if (length(chains_y[[i]])==0) starts[i] else tail(chains_y[[i]],1)

    res <- gibbs_bivariate(a,b,n,n_iter=block+1,y0=y0)
    chains_y[[i]] <- c(chains_y[[i]], res$y[-1])
  }

  mat <- t(sapply(chains_y, identity))
  burn <- floor(0.2*ncol(mat))
  mat <- mat[, -(1:burn), drop=FALSE]

  Rhat <- gelman_rhat(mat)
  cat("Y 的 R-hat =", Rhat, "\n")
  if (Rhat < 1.2) {
    cat("==> 收敛\n")
    break
  }
}

## -----------------------------------------------------------------------------
# 合并所有链的 y
y_samples <- unlist(chains_y)

hist(y_samples, breaks=40, freq=FALSE,
     main="Gibbs sampler: marginal of Y",
     xlab="Y")

## ----start9, include=FALSE----------------------------------------------------
library(scales)
library(boot)
knitr::opts_chunk$set(echo = TRUE)
# 设置R的图形输出字体为系统默认的中文字体
par(family = "STHeiti")


## -----------------------------------------------------------------------------
## ---------- (1) 准备数据 ----------
u <- c(11, 8, 27, 13, 14, 0, 23, 10, 24, 2)
v <- c(12, 9, 28, 14, 17, 1, 24, 11, 25, 3)
n <- length(u)

## ---------- (2) 区间删失指数分布的 log-likelihood ----------
# L(λ) = ∏ P(u_i < X_i < v_i) = ∏(exp(-λ u_i) - exp(-λ v_i))
loglik_exp_int <- function(lambda, u, v) {
  term <- exp(-lambda * u) - exp(-lambda * v)
  sum(log(term))
}

## score 和 Hessian（用于 Newton–Raphson）
score_exp_int <- function(lambda, u, v) {
  a   <- exp(-lambda * u) - exp(-lambda * v)
  ap  <- -u * exp(-lambda * u) + v * exp(-lambda * v)
  sum(ap / a)
}

hess_exp_int <- function(lambda, u, v) {
  a   <- exp(-lambda * u) - exp(-lambda * v)
  ap  <- -u * exp(-lambda * u) + v * exp(-lambda * v)
  app <-  u^2 * exp(-lambda * u) - v^2 * exp(-lambda * v)
  sum(app / a - (ap / a)^2)
}

## ---------- (3) Newton–Raphson 求 MLE ----------
nr_exp_int <- function(lambda0, u, v, tol = 1e-8, maxit = 100) {
  lam   <- lambda0
  path  <- lam
  for (k in 1:maxit) {
    s  <- score_exp_int(lam, u, v)   # 一阶导数
    h  <- hess_exp_int(lam, u, v)    # 二阶导数
    lam_new <- lam - s / h           # N–R 更新
    path <- c(path, lam_new)
    if (abs(lam_new - lam) < tol) break
    lam <- lam_new
  }
  list(lambda = lam, iter = length(path) - 1, path = path)
}

nr_res <- nr_exp_int(lambda0 = 0.1, u, v)
nr_res$lambda    # N–R 收敛的极大似然估计
nr_res$iter      # 迭代次数

## ---------- (4) EM 算法 ----------
# E-step 需要 E[X | u < X < v, λ]，对截断 Exp(λ) 的期望：
# E[X | a<X<b] = 1/λ + (a e^{-λa} - b e^{-λb}) / (e^{-λa} - e^{-λb})
E_trunc_exp <- function(lambda, u, v) {
  1 / lambda + (u * exp(-lambda * u) - v * exp(-lambda * v)) /
    (exp(-lambda * u) - exp(-lambda * v))
}

em_exp_int <- function(lambda0, u, v, tol = 1e-8, maxit = 100) {
  lam  <- lambda0
  path <- lam
  n    <- length(u)
  for (k in 1:maxit) {
    Ex  <- E_trunc_exp(lam, u, v)     # E-step 计算 E[X_i | interval, λ^(k)]
    lam_new <- n / sum(Ex)           # M-step：最大化 Q 得到 λ^(k+1)
    path <- c(path, lam_new)
    if (abs(lam_new - lam) < tol) break
    lam <- lam_new
  }
  list(lambda = lam, iter = length(path) - 1, path = path)
}

em_res <- em_exp_int(lambda0 = 0.1, u, v)
em_res$lambda   # EM 收敛的极大似然估计
em_res$iter     # 迭代次数

## ---------- (5) 两种算法的路径 ----------
data.frame(
  step = 0:max(nr_res$iter, em_res$iter),
  lambda_NR = c(nr_res$path,
                rep(NA, max(0, em_res$iter - nr_res$iter))),
  lambda_EM = c(em_res$path,
                rep(NA, max(0, nr_res$iter - em_res$iter)))
)


## -----------------------------------------------------------------------------
## ---------- (1) 几何分布生成函数 ----------
# P(T = k) = p^k (1 - p), k = 0,1,2,...
rgeom_surv <- function(n, p) {
  out <- integer(n)
  for (i in 1:n) {
    k <- 0L
    # 每期以概率p存活，(1-p)失败
    while (runif(1) < p) k <- k + 1L
    out[i] <- k
  }
  out
}

## ---------- (2) 不同已达年龄 a 时的条件期望 ----------
set.seed(123)
p  <- 0.8
T  <- rgeom_surv(2e5, p)    # 模拟总寿命T

for (a in c(0, 3, 5, 10)) {
  R <- T[T >= a] - a        # 只看已经活到a的人，其剩余寿命
  cat("a =", a,
      "  条件样本均值 E[R | T>=a] ≈", mean(R),
      "  理论值 p/(1-p) =", p/(1-p), "\n")
}

## ---------- (3) μ = p/(1-p) 的后验密度 ----------
# 注意：μ 的后验密度表达式里并没有出现“年龄”这一参数
f.mu <- function(x) {
  # 这里直接抄书上示例代码（432,5 来自例 11.3 的贝塔后验）
  exp(-lbeta(432, 5) + 431 * log(x) - 431 * log(1 + x) - 6 * log(1 + x))
}

curve(f.mu, from = 0, to = 400,
      xlab = "expected future lifetime μ = p/(1-p)", ylab = "posterior density")


## -----------------------------------------------------------------------------
# 约束写成 A1 %*% x <= b1
A1 <- rbind(
  c(2,  1, 1),   # 2x + y + z <= 2
  c(1, -1, 3)    # x - y + 3z <= 3
)
b1 <- c(2, 3)

# simplex 默认是 maximize a^T x
# 本题是 minimize 4x + 2y + 9z，相当于 maximize -(4x + 2y + 9z)
a <- c(-4, -2, -9)

res <- simplex(a = a, A1 = A1, b1 = b1, maxi = TRUE)

res$soln   # 最优解 (x*, y*, z*)
res$value  # 最大化目标值 a^T x* = -(最小值)

cat("最优解 (x, y, z) = ", res$soln, "\n")
cat("原问题目标函数最小值 = ", -res$value, "\n")

## ----start10, include=FALSE---------------------------------------------------
library(scales)
knitr::opts_chunk$set(echo = TRUE)
# 设置R的图形输出字体为系统默认的中文字体
par(family = "STHeiti")


## -----------------------------------------------------------------------------
parallel_lapply <- function(FUN, ..., FUN.VALUE) {
  inputs <- list(...)
  n <- length(inputs[[1]])   # 假设所有输入长度一致

  # 使用 Map() 平行迭代 inputs 的各个位置
  results <- Map(function(i) {
    args <- lapply(inputs, `[[`, i)
    do.call(FUN, args)
  }, seq_len(n))

  # 用 vapply 强制统一输出格式
  vapply(results, identity, FUN.VALUE = FUN.VALUE)
}

## --------- 测试 ----------
x <- 1:5
y <- 6:10

parallel_lapply(function(a, b) a + b,
                x, y,
                FUN.VALUE = numeric(1))

## -----------------------------------------------------------------------------
## fast chi-square test: 输入为两个 numeric 向量 x、y, 仅返回 Pearson χ² 统计量
chisq_test_fast <- function(x, y) {
  # 总计
  row_sum <- c(sum(x), sum(y))
  col_sum <- x + y
  total   <- row_sum[1] + row_sum[2]

  # 期望值 E_ij = (row_sum_i * col_sum_j) / total
  E1 <- row_sum[1] * col_sum / total
  E2 <- row_sum[2] * col_sum / total

  # χ² = Σ (O - E)^2 / E
  sum((x - E1)^2 / E1 + (y - E2)^2 / E2)
}

## 测试
x <- c(10, 20, 30)
y <- c(15, 25, 40)

chisq_test_fast(x, y)

## 比较原版（统计量一致）
chisq.test(rbind(x, y))$statistic

## -----------------------------------------------------------------------------
table_fast <- function(x, y) {
  # 假设 x,y 是正整数
  nx <- max(x)
  ny <- max(y)
  tab <- matrix(0L, nrow = nx, ncol = ny)

  for (i in seq_along(x)) {
    tab[x[i], y[i]] <- tab[x[i], y[i]] + 1L
  }
  tab
}

## 测试
x <- sample(1:3, 10000, TRUE)
y <- sample(1:4, 10000, TRUE)

tab1 <- table_fast(x, y)
tab2 <- table(x, y)

all.equal(tab1, unclass(tab2))   # 结构一致

## -----------------------------------------------------------------------------
chisq_fast_from_table <- function(tab) {
  row_sum <- rowSums(tab)
  col_sum <- colSums(tab)
  total   <- sum(tab)

  E <- outer(row_sum, col_sum) / total
  sum((tab - E)^2 / E)
}

# 应用
tab <- table_fast(x, y)
chisq_fast_from_table(tab)

## -----------------------------------------------------------------------------
library(Rcpp)
library(microbenchmark)

## -----------------------------------------------------------------------------
## 观测计数
n1 <- 125; n2 <- 18; n3 <- 20; n4 <- 34

## 后验 log 密度（只差常数）------------------------------------
logpost_theta <- function(theta) {
  # theta 在 (0,1) 以外时密度为 0（log = -Inf）
  ifelse(theta <= 0 | theta >= 1, -Inf, {
    p1 <- 0.5 + theta / 4
    p2 <- (1 - theta) / 4
    p3 <- p2
    p4 <- theta / 4
    n1 * log(p1) + n2 * log(p2) + n3 * log(p3) + n4 * log(p4)
  })
}

## 随机游走 Metropolis 抽样函数（R 版）-----------------------
rw_theta_R <- function(n, theta0 = 0.5, sigma = 0.05) {
  out <- numeric(n)
  out[1] <- theta0
  cur  <- theta0
  lp_cur <- logpost_theta(cur)

  for (i in 2:n) {
    prop <- rnorm(1, mean = cur, sd = sigma)  # 正态步长
    lp_prop <- logpost_theta(prop)

    # 接受概率
    log_alpha <- lp_prop - lp_cur
    if (log(runif(1)) < log_alpha) {
      cur    <- prop
      lp_cur <- lp_prop
    }
    out[i] <- cur
  }
  out
}

## -----------------------------------------------------------------------------
set.seed(123)
n_sim  <- 10000
theta0 <- 0.5
sigma  <- 0.05

# R 版样本
theta_R   <- rw_theta_R(n_sim, theta0, sigma)

# C++ 版样本
theta_cpp <- SA24204189::rw_theta_cpp(n_sim, theta0, sigma)

## qq 图比较两种实现的样本分布 -----------------------------
qqplot(theta_R, theta_cpp,
       xlab = "R sampler", ylab = "Rcpp sampler",
       main = "QQ-plot of posterior draws of theta")
abline(0, 1, col = "red", lwd = 2)


## -----------------------------------------------------------------------------
bench <- microbenchmark(
  R   = rw_theta_R(n_sim, theta0, sigma),
  Rcpp = SA24204189::rw_theta_cpp(n_sim, theta0, sigma),
  times = 50L
)
bench
boxplot(bench, main = "R vs Rcpp runtime")

## ----results='asis', echo=FALSE-----------------------------------------------
# 依次展示11次作业
parts <- sort(list.files("homework_parts", pattern = "\\.Rmd$", full.names = TRUE))

for (f in parts) {
  message(">>> knitting child: ", basename(f))   
  txt <- tryCatch(
    knitr::knit_child(f, quiet = FALSE),
    error = function(e) {
      message("!!! FAILED in: ", basename(f))
      stop(e)
    }
  )
  cat(txt, sep = "\n")
}

