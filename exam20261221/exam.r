
setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/exam20261221/")

exam5 = read.csv("exam5.csv")
exam6 = read.csv("exam6.csv")



## ---------------------------------------------------------------------------
## 1(1) Pareto(a,b): F(x) = 1 - (b/x)^a, x >= b > 0
##      令 F(x)=u 得 x = b/(1-u)^(1/a)
## ---------------------------------------------------------------------------
rpareto = function(n, a, b)
{
  u = runif(n)
  x = b / (1 - u)^(1 / a)
  return(x)
}

## ---------------------------------------------------------------------------
## 1(2) Beta(2,2): f(x)=6x(1-x), 提议密度 g(x)=U(0,1) 的密度 1
##      取上界常数 c=6 (f(x) <= 6*g(x)), 接受条件
##          u <= f(x)/(c*g(x)) = x(1-x)
##      即 x*(1-x) > u
## ---------------------------------------------------------------------------
rbeta22 = function(n)
{
  k = j = 0; y = rep(0, n)
  while (k < n) {
    u = runif(1)
    j = j + 1
    x = runif(1)
    if (x * (1 - x) > u)
    { k = k + 1; y[k] = x }
  }
  return(list(y = y, j = j))
}

## ---------------------------------------------------------------------------
## 1(3) 混合正态: p N(mu1, sigma1^2) + (1-p) N(mu2, sigma2^2)
##      先抽第 1 个分量的样本个数 n1 ~ Binomial(n,p), n2=n-n1
## ---------------------------------------------------------------------------
rnorm.mix = function(n, p, mu1, mu2, sigma1, sigma2)
{
  n1 = rbinom(1, size = n, prob = p)
  n2 = n - n1
  x1 = rnorm(n1, mu1, sigma1)
  x2 = rnorm(n2, mu2, sigma2)
  x = c(x1, x2)
  return(x[sample(1:n)])
}

## ---------------------------------------------------------------------------
## 1(4) 标准 Cauchy 目标密度 f(x)=1/(pi(1+x^2)), 提议分布取 t(2) 独立抽样
##      q(y)=dt(y, df=2), MH 接受率
##        alpha = [f(y) q(xt)] / [f(xt) q(y)]
## ---------------------------------------------------------------------------
rmh.cauchy = function(m)
{
  x = rep(0, m)
  x[1] = rt(1, df = 2)
  k = 0
  u = runif(m)
  y = rt(m, df = 2)
  for (i in 2:m)
  {
    xt = x[i - 1]
    num = dcauchy(y[i]) * dt(xt, df = 2)
    den = dcauchy(xt) * dt(y[i], df = 2)
    if (u[i] <= num / den)
    { x[i] = y[i] }
    else
    { x[i] = xt; k = k + 1 }
  }
  return(list(x = x, reject = k / m))
}

## 简单验证: 运行第 1 题各生成器
set.seed(2026)
x1 = rpareto(1000, 2, 2)
cat("1(1) Pareto(2,2) 前6个:", round(head(x1), 4), " 最小值 =", round(min(x1), 4), "\n")

set.seed(2026)
b2 = rbeta22(1000)
cat("1(2) Beta(2,2) 均值 =", round(mean(b2$y), 4),
    " (理论 0.5), 方差 =", round(var(b2$y), 4),
    " (理论 0.05), 接受率 =", round(1000 / b2$j, 4), "\n")

set.seed(2026)
xm = rnorm.mix(10000, 0.6, 1, 4, 1, 1)
cat("1(3) 混合正态均值 =", round(mean(xm), 4),
    " (理论", round(0.6*1 + 0.4*4, 4), ")\n")

set.seed(2026)
chain = rmh.cauchy(10000)
cat("1(4) MH 链长 =", length(chain$x),
    " 拒绝率 =", round(chain$reject, 4),
    " 链中位数 =", round(median(chain$x), 4), "\n")



## I = int_0^1 e^{-x^2}/(1+x) dx
g2 = function(x) exp(-x^2) / (1 + x)

set.seed(123)
m2 = 10000

## (1) 单次估计
x2 = runif(m2)
theta.simple = mean(g2(x2))

u2 = runif(m2 / 2)
theta.anti = mean(c(g2(u2), g2(1 - u2)))

cat("2(1) 简单 Monte Carlo 估计 =", round(theta.simple, 3), "\n")
cat("2(1) 对偶变量法估计       =", round(theta.anti, 3), "\n")
cat("     数值积分真值         =", round(integrate(g2, 0, 1)$value, 6), "\n")

## (2) 重复模拟 N=1000 次, 估计两个估计量的方差
N2 = 1000
est.simple = est.anti = numeric(N2)
for (i in 1:N2)
{
  xs = runif(m2)
  est.simple[i] = mean(g2(xs))
  uu = runif(m2 / 2)
  est.anti[i] = mean(c(g2(uu), g2(1 - uu)))
}
var.simple = var(est.simple)
var.anti = var(est.anti)
cat("2(2) 简单 Monte Carlo 方差 =", var.simple, "\n")
cat("2(2) 对偶变量法方差       =", var.anti, "\n")
cat("     方差缩减比例 =", (var.simple - var.anti) / var.simple, "\n")

## (3) 结论: 对偶变量法方差明显更小, 因为 g(x) 在 [0,1] 上单调递减,
##     g(U) 与 g(1-U) 负相关, 配对后波动相互抵消.



## Poisson(lambda) 的近似 1-alpha 置信区间:
##     Xbar +/- z_{alpha/2} * sqrt(Xbar/n)
m3 = 1000
lam3 = 50
alpha3 = 0.05
zq3 = qnorm(1 - alpha3 / 2)

n.vec3 = c(30, 50)
res3 = matrix(0, nrow = 2, ncol = 2,
              dimnames = list(c("n=30", "n=50"), c("Prob", "Inter")))

for (k in 1:2)
{
  n = n.vec3[k]
  set.seed(1221)
  cover = len = numeric(m3)
  for (j in 1:m3)
  {
    x = rpois(n, lambda = lam3)
    barx = mean(x)
    lo = barx - zq3 * sqrt(barx / n)
    hi = barx + zq3 * sqrt(barx / n)
    cover[j] = (lam3 >= lo & lam3 <= hi)
    len[j] = hi - lo
  }
  res3[k, ] = c(mean(cover), mean(len))
}
cat("3(2) 表1: 覆盖率 Prob 与平均长度 Inter\n")
print(round(res3, 3))
## (3) 结论: 覆盖率达到名义水平 0.95 附近, n 增大时平均长度变短(精度提高).



## H0: mu1=mu2  <->  H1: mu1 != mu2
## 方法1: 参数 t 检验, T1 ~ t(m+n-2)
## 方法2: Mann-Whitney 非参数检验, T2 ~ N(0,1)
m4 = 100
n4 = 150
mu1.4 = 0
sigma4 = 1
alpha4 = 0.05
N4 = 1000
mu2.vec4 = c(0.3, 0.4, 0.5)

tq4 = qt(1 - alpha4 / 2, df = m4 + n4 - 2)
zq4 = qnorm(1 - alpha4 / 2)

res4 = matrix(0, nrow = 3, ncol = 2,
              dimnames = list(paste0("mu2=", mu2.vec4),
                              c("POWER1", "POWER2")))

for (k in 1:3)
{
  mu2 = mu2.vec4[k]
  set.seed(1221)
  power1 = power2 = numeric(N4)

  for (i in 1:N4)
  {
    ## Step 2: 生成两组简单随机样本
    x = rnorm(m4, mean = mu1.4, sd = sigma4)
    y = rnorm(n4, mean = mu2,   sd = sigma4)

    ## Step 3: 计算两种检验统计量
    xbar = mean(x); ybar = mean(y)
    sx2 = var(x); sy2 = var(y)
    sp2 = ((m4 - 1) * sx2 + (n4 - 1) * sy2) / (m4 + n4 - 2)
    T1 = (xbar - ybar) / sqrt((1/m4 + 1/n4) * sp2)

    U = sum(outer(x, y, FUN = ">"))
    T2 = (U - m4 * n4 / 2) / sqrt(m4 * n4 * (m4 + n4 + 1) / 12)

    ## Step 4: 判断是否拒绝 H0
    power1[i] = (abs(T1) >= tq4)
    power2[i] = (abs(T2) >= zq4)
  }

  ## Step 5: 经验功效
  res4[k, ] = c(mean(power1), mean(power2))
}
cat("4(1) 表2: 两种检验方法经验功效比较\n")
print(round(res4, 4))
## (2) 结论: 随着 mu2 增大(与 mu1 差距增大), 两种检验功效均提高;
##     在正态总体下参数 t 检验功效略高于非参数 Mann-Whitney 检验.



x5 = exam5[[1]]
m5 = length(x5)          # 600 个观测值
n5 = 1000                # 总体本量, 400 个未观测
r5 = n5 - m5

## ---------------------------------------------------------------------------
## 方法1: 忽略缺失, 观测数据 x1..x600 ~ N(mu, sigma^2)
##   5(1) MLE:
##        mu_hat = (1/m) sum x_i
##        sigma2_hat = (1/m) sum (x_i - mu_hat)^2
## ---------------------------------------------------------------------------
mu.mle = mean(x5)
sigma2.mle = mean((x5 - mu.mle)^2)
cat("5(1) MLE 表达式: mu_hat = mean(x), sigma2_hat = mean((x-mu_hat)^2)\n")
cat("5(2) 方法1 MLE: mu_hat =", round(mu.mle, 2),
    "  sigma2_hat =", round(sigma2.mle, 2), "\n")

## 5(3) 方法1 的 Bootstrap 偏差与标准误, B=2000
set.seed(1221)
B5 = 2000
boot.mu.mle = numeric(B5)
for (b in 1:B5)
{
  idx = sample(1:m5, size = m5, replace = TRUE)
  boot.mu.mle[b] = mean(x5[idx])
}
bias.mle = mean(boot.mu.mle) - mu.mle
se.mle = sd(boot.mu.mle)
cat("5(3) Bootstrap 偏差 =", sprintf("%.2f", bias.mle),
    "  标准误 =", sprintf("%.2f", se.mle), "\n")
cat("     精确值: bias =", bias.mle, " se =", se.mle, "\n")

## ---------------------------------------------------------------------------
## 方法2: 考虑 n=1000, 其中 x1..x600 已观测, x601..x1000 缺失.
##   EM 迭代 (记 m=600, r=n-m=400, 当前参数 (mu^(t), sigma2^(t))):
##     E 步:
##       s1 = sum_{i=1}^m x_i + r * mu^(t)
##       s2 = sum_{i=1}^m x_i^2 + r * ((mu^(t))^2 + sigma2^(t))
##     M 步:
##       mu^(t+1) = s1 / n
##       sigma2^(t+1) = s2 / n - (mu^(t+1))^2
## ---------------------------------------------------------------------------
em.normal.missing = function(x, n = 1000, mu0 = 0, sigma20 = 1,
                             eps = 1e-4, max.iter = 100)
{
  m = length(x)
  sx = sum(x)
  sx2 = sum(x^2)

  mu = mu0
  sigma2 = sigma20
  hist = matrix(NA, nrow = max.iter + 1, ncol = 2)
  hist[1, ] = c(mu, sigma2)
  iter = 0

  for (t in 1:max.iter)
  {
    ## E 步: 用当前参数补上缺失部分的充分统计量
    s1 = sx + (n - m) * mu
    s2 = sx2 + (n - m) * (mu^2 + sigma2)

    ## M 步: 正态分布的 MLE 更新
    mu.new = s1 / n
    sigma2.new = s2 / n - mu.new^2
    hist[t + 1, ] = c(mu.new, sigma2.new)
    iter = t

    ## 绝对收敛准则
    if (max(abs(mu.new - mu), abs(sigma2.new - sigma2)) < eps)
    {
      mu = mu.new
      sigma2 = sigma2.new
      break
    }
    mu = mu.new
    sigma2 = sigma2.new
  }

  list(mu = mu, sigma2 = sigma2, iter = iter,
       hist = hist[1:(iter + 1), , drop = FALSE])
}

cat("5(4) EM 迭代公式见上: mu_new=(sum(x)+r*mu)/n;",
    " sigma2_new=[sum(x^2)+r*(mu^2+sigma2)]/n - mu_new^2\n")

em.fit = em.normal.missing(x5, n = 1000, mu0 = 0, sigma20 = 1,
                           eps = 1e-4, max.iter = 100)
cat("5(5) 方法2 EM: mu_tilde =", round(em.fit$mu, 2),
    "  sigma2_tilde =", round(em.fit$sigma2, 2),
    "  (迭代", em.fit$iter, "次)\n")

## 5(6) EM 估计 mu_tilde 的 Bootstrap 偏差与标准误, B=2000
set.seed(1221)
boot.mu.em = numeric(B5)
for (b in 1:B5)
{
  idx = sample(1:m5, size = m5, replace = TRUE)
  fit.b = em.normal.missing(x5[idx], n = 1000, mu0 = 0, sigma20 = 1,
                            eps = 1e-4, max.iter = 100)
  boot.mu.em[b] = fit.b$mu
}
bias.em = mean(boot.mu.em) - em.fit$mu
se.em = sd(boot.mu.em)
cat("5(6) Bootstrap 偏差 =", sprintf("%.2f", bias.em),
    "  标准误 =", sprintf("%.2f", se.em), "\n")
cat("     精确值: bias =", bias.em, " se =", se.em, "\n")

## 结论: 在缺失完全随机且缺失部分与观测部分同分布时, EM 估计收敛到
##       观测数据 MLE (两者 mu、sigma2 几乎相同); Bootstrap 偏差近 0,
##       标准误也几乎相同. 说明忽略缺失与 EM 在本题设置下结论一致,
##       但 EM 能规范地利用“总样本量 n=1000、缺失 r=400”的缺失数据结构.



x6 = exam6[[1]]
n6 = length(x6)

## (1) 对数似然及其一阶、二阶导数 (尺度参数为 1)
##   l(mu)  = -n log(pi) - sum log(1 + (x_i - mu)^2)
##   l'(mu) = sum 2(x_i - mu)/(1 + (x_i - mu)^2)
##   l''(mu)= sum 2((x_i - mu)^2 - 1)/(1 + (x_i - mu)^2)^2
cauchy.dlogL = function(mu, x)
{
  sum(2 * (x - mu) / (1 + (x - mu)^2))
}
cauchy.d2logL = function(mu, x)
{
  sum(2 * ((x - mu)^2 - 1) / (1 + (x - mu)^2)^2)
}

## (2) Newton 法求 MLE: 初值取样本中位数, eps=1e-4, max.iter=200
newton.cauchy = function(x, mu0 = median(x), eps = 1e-4, max.iter = 200)
{
  mu = mu0
  hist = numeric(max.iter + 1)
  hist[1] = mu
  iter = 0

  for (t in 1:max.iter)
  {
    g = cauchy.dlogL(mu, x)
    h = cauchy.d2logL(mu, x)
    mu.new = mu - g / h
    hist[t + 1] = mu.new
    iter = t

    if (abs(mu.new - mu) < eps)
    {
      mu = mu.new
      break
    }
    mu = mu.new
  }

  list(mu = mu, iter = iter, hist = hist[1:(iter + 1)])
}

fit6 = newton.cauchy(x6, mu0 = median(x6), eps = 1e-4, max.iter = 200)
cat("6(2) 初值 median =", round(median(x6), 4),
    " Newton MLE mu_hat =", round(fit6$mu, 2),
    " (精确值", round(fit6$mu, 6), ", 迭代", fit6$iter, "次)\n")

## (3) Jackknife 估计偏差与标准误
mu.jack = numeric(n6)
for (i in 1:n6)
{
  xi = x6[-i]
  mu.jack[i] = newton.cauchy(xi, mu0 = median(xi), eps = 1e-4,
                             max.iter = 200)$mu
}
bias.jack = (n6 - 1) * (mean(mu.jack) - fit6$mu)
se.jack = ((n6 - 1) / sqrt(n6)) * sd(mu.jack)
cat("6(3) Jackknife 偏差 =", round(bias.jack, 3),
    "  标准误 =", round(se.jack, 3), "\n")
cat("     精确值: bias =", bias.jack, " se =", se.jack, "\n")

## (4) Newton 算法代码即上面 newton.cauchy() 函数.
cat("\n==================== 全部计算完成 ====================\n")
