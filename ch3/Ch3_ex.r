### 第3章习题：用第3章的 Monte Carlo 方法求解
### 题1 对应 Ch31_Est.r（MSE 的 Monte Carlo 估计、修整均值）
### 题2、3 对应 Ch32_CI.r（区间估计的覆盖率与平均长度）
### 题4 对应 Ch33_Test.r（经验第一类错误率、经验功效、功效曲线）

## ============================================================
## 题1：标准 Cauchy 分布样本的截尾均值 X_{[-k]} 的 MSE
##      X_{[-k]} = mean(x[(k+1):(n-k)]) ，即去掉两端各 k 个观测
##      真实位置参数为 0，故 MSE = E[ X_{[-k]}^2 ]
## ============================================================
n = 20
m = 10000                                   # Monte Carlo 重复次数
k.max = n/2 - 1                             # k = 1,...,9
k.vec = 1:k.max

res1 = matrix(0, nrow = k.max, ncol = 4)
set.seed(999)

for (k in k.vec)
{
  tmean = numeric(m)
  for (i in 1:m)
  {
    x = sort(rcauchy(n, location = 0, scale = 1))   # 标准 Cauchy
    tmean[i] = mean(x[(k + 1):(n - k)])             # k 次截尾均值
  }
  res1[k, ] = c(k, n - 2*k, mean(tmean^2), sd(tmean^2)/sqrt(m))
}

colnames(res1) = c("k", "n-2k", "MSE", "MSE.se")
cat("\n题1：Cauchy 截尾均值的 MSE (n = 20, m = 10000)\n")
print(as.data.frame(res1), row.names = FALSE, digits = 4)

## 图：MSE 随 k 的变化
jpeg("fig_ch3ex_cauchy.jpeg", height = 800, width = 1200, quality = 100)
plot(res1[,1], res1[,3], type = "b", pch = 19, log = "y",
     xlab = "k (number trimmed from each end)", ylab = "MSE",
     main = "MSE of trimmed mean, standard Cauchy (n=20)")
arrows(res1[,1], res1[,3] - 1.96*res1[,4], res1[,1], res1[,3] + 1.96*res1[,4],
       angle = 90, code = 3, length = 0.05)
dev.off()

## ============================================================
## 题2：对数正态分布 LN(mu, sigma^2) 中 mu 的置信区间
##      Y = log X ~ N(mu, sigma^2)，sigma 未知时用 t 区间：
##      Ybar +/- t_{1-alpha/2}(n-1) * Sy / sqrt(n)
## ============================================================
mu.ln = 0; sigma.ln = 1; n2 = 50
alpha = 0.05; m2 = 10000
tq = qt(1 - alpha/2, df = n2 - 1)

set.seed(999)
cover2 = len2 = numeric(m2)
for (j in 1:m2)
{
  x = rlnorm(n2, meanlog = mu.ln, sdlog = sigma.ln)
  y = log(x)
  lo = mean(y) - tq * sd(y) / sqrt(n2)
  hi = mean(y) + tq * sd(y) / sqrt(n2)
  cover2[j] = (mu.ln >= lo & mu.ln <= hi)
  len2[j]   = hi - lo
}

cat("\n题2：对数正态 mu 的 t 置信区间 (mu=0, sigma=1, n=50, alpha=0.05, m=10000)\n")
cat("覆盖率 =", mean(cover2),
    " (标准误 =", sqrt(mean(cover2)*(1-mean(cover2))/m2), ")\n")
cat("平均区间长度 =", mean(len2), "\n")
cat("理论长度 =", 2*qt(1-alpha/2, n2-1)*sigma.ln/sqrt(n2), "\n")

jpeg("fig_ch3ex_ci_lognormal.jpeg", height = 800, width = 1200, quality = 100)
plot(1:m2, cumsum(cover2)/(1:m2), type = "l", ylim = c(0.9, 1),
     xlab = "Monte Carlo replication", ylab = "cumulative coverage",
     main = "CI coverage for lognormal mu (t interval)")
abline(h = 1 - alpha, col = "red", lty = 2)
dev.off()

## ============================================================
## 题3：Poisson 分布 P(lambda) 中 lambda 的近似置信区间
##      lambda.hat +/- z_{1-alpha/2} * sqrt(lambda.hat / n)
##      对不同 lambda 用 Monte Carlo 检查覆盖率
## ============================================================
n3 = 50; m3 = 10000
lambda.vec = c(1, 5, 10, 30)
zq = qnorm(1 - alpha/2)
res3 = matrix(0, nrow = length(lambda.vec), ncol = 4)

for (k in 1:length(lambda.vec))
{
  lambda = lambda.vec[k]
  set.seed(999)
  cover3 = len3 = numeric(m3)
  for (j in 1:m3)
  {
    x = rpois(n3, lambda = lambda)
    lhat = mean(x)
    lo = lhat - zq * sqrt(lhat / n3)
    hi = lhat + zq * sqrt(lhat / n3)
    cover3[j] = (lambda >= lo & lambda <= hi)
    len3[j]   = hi - lo
  }
  res3[k, ] = c(lambda, mean(cover3),
                sqrt(mean(cover3)*(1-mean(cover3))/m3), mean(len3))
}

colnames(res3) = c("lambda", "coverage", "coverage.se", "avg.length")
cat("\n题3：Poisson lambda 的近似置信区间 (n=50, alpha=0.05, m=10000)\n")
print(as.data.frame(res3), row.names = FALSE, digits = 4)

jpeg("fig_ch3ex_ci_poisson.jpeg", height = 800, width = 1200, quality = 100)
plot(res3[,1], res3[,2], type = "b", pch = 19, ylim = c(0.85, 1),
     xlab = expression(lambda), ylab = "coverage",
     main = "Coverage of Wald CI for Poisson lambda")
abline(h = 1 - alpha, col = "red", lty = 2)
dev.off()

## ============================================================
## 题4：N(mu, sigma^2) 的检验 H0: mu=500 <-> H1: mu != 500
##      n = 20，sigma 未知，使用 t 检验
## ============================================================
n4 = 20
mu0 = 500
sigma4 = 100
m4 = 1000
alpha4 = 0.05
tq4 = qt(1 - alpha4/2, df = n4 - 1)

## (1) 经验第一类错误率（H0 为真，mu = 500）
set.seed(999)
e4 = numeric(m4)
for (i in 1:m4)
{
  x = rnorm(n4, mean = mu0, sd = sigma4)
  tobs = sqrt(n4) * (mean(x) - mu0) / sd(x)
  e4[i] = (abs(tobs) >= tq4)
}
error1 = mean(e4)
error1.se = sqrt(error1*(1-error1)/m4)
cat("\n题4(1)：经验第一类错误率 =", error1, " (标准误 =", error1.se, ")\n")

## (2) 经验功效（mu 取不同真值）
mu.vec = seq(450, 650, by = 10)
pow = numeric(length(mu.vec))

for (k in 1:length(mu.vec))
{
  set.seed(999)
  p4 = numeric(m4)
  for (i in 1:m4)
  {
    x = rnorm(n4, mean = mu.vec[k], sd = sigma4)
    tobs = sqrt(n4) * (mean(x) - mu0) / sd(x)
    p4[i] = (abs(tobs) >= tq4)
  }
  pow[k] = mean(p4)
}
pow.se = sqrt(pow*(1-pow)/m4)

## 理论功效（非中心 t 分布，仅作参考）
delta = sqrt(n4) * (mu.vec - mu0) / sigma4
pow.theory = pt(-tq4, df = n4 - 1, ncp = delta) +
             1 - pt(tq4, df = n4 - 1, ncp = delta)

cat("\n题4(2)：经验功效（alpha=0.05, m=1000, n=20, sigma=100）\n")
res4 = data.frame(mu = mu.vec, power = round(pow, 4),
                  power.se = round(pow.se, 4),
                  power.theory = round(pow.theory, 4))
print(res4, row.names = FALSE)

## (3) 经验功效曲线
jpeg("fig_ch3ex_power.jpeg", height = 800, width = 1200, quality = 100)
plot(mu.vec, pow, type = "b", pch = 19, ylim = c(0, 1),
     xlab = expression(mu), ylab = "power",
     main = "Empirical power curve (two-sided t test, n=20)")
idx = pow.se > 0                              # 跳过 se=0（功效=1）的点，避免画零长度误差棒
arrows(mu.vec[idx], pow[idx] - 1.96*pow.se[idx],
       mu.vec[idx], pow[idx] + 1.96*pow.se[idx],
       angle = 90, code = 3, length = 0.04)
lines(mu.vec, pow.theory, lty = 2, col = "red")
abline(h = alpha4, lty = 3)
abline(v = mu0, lty = 3)
legend("bottomright", c("empirical power", "theoretical power", "alpha = 0.05"),
       pch = c(19, NA, NA), lty = c(1, 2, 3),
       col = c("black", "red", "black"))
dev.off()
