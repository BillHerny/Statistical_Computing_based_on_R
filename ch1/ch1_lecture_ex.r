## =====================================================================
## 第1章 课后习题 / Chapter 1 Exercises
## 文件 / file: ch1_lecture_ex.r
##
## 第1题  Pareto(a, b) 分布：逆变换法            / inverse transform
## 第2题  离散分布：逆变换法 vs sample() 函数    / inverse transform vs sample()
## 第3题  Beta(3, 2) 分布：接受-拒绝法           / acceptance-rejection
## 第4题  对数正态 LN(mu, sigma^2)：变换法       / transformation method
## 第5题  一维混合正态 p*N(0,1)+(1-p)*N(3,1)     / 1-D normal mixture
## 第6题  三维多元正态：特征/SVD/Choleski 分解   / three decompositions
## =====================================================================


## =====================================================================
## 第 1 题：Pareto(a, b) 分布 / Problem 1: the Pareto(a, b) distribution
## 分布函数 / distribution function:
##      F(x) = 1 - (b/x)^a,   x >= b > 0,   a > 0
## =====================================================================

## ---------------------------------------------------------------------
## (1) 推导逆变换函数 F^{-1}(u) / Derive the inverse transform function
## ---------------------------------------------------------------------
# 令 F(x) = u，逐步反解 / set F(x) = u and solve for x step by step:
#
#     u = 1 - (b/x)^a
#     =>  (b/x)^a = 1 - u            # 移项 / rearrange
#     =>  b/x     = (1 - u)^(1/a)    # 两边开 a 次方 / take the a-th root
#     =>  x       = b / (1 - u)^(1/a) = b * (1 - u)^(-1/a)
#
# 因为 U ~ U(0,1) 时 (1 - U) 同样服从 U(0,1)，所以也常写成等价的
#     F^{-1}(u) = b * u^(-1/a)
# 下面代码统一用前一种形式。
#
# Since (1 - U) is again Uniform(0,1) when U is, the equivalent form
# b * u^(-1/a) is also common; the code below uses the first form.
#
# 结论 / Result:   F^{-1}(u) = b * (1 - u)^(-1/a)

qpareto = function(u, a, b)
# Pareto(a, b) 的分位数函数（即逆变换函数）。
# Quantile (= inverse CDF) function of the Pareto(a, b) distribution.
{
    b / (1 - u)^(1 / a)
    # 逆变换公式 / the inverse transform formula
}

rpareto = function(n, a, b)
# 用逆变换法从 Pareto(a, b) 生成 n 个随机样本的函数。
# R function generating n Pareto(a, b) samples by the inverse transform method.
{
    u = runif(n)
    # n 个 [0, 1) 均匀随机数 / n uniform random numbers in [0, 1)
    qpareto(u, a, b)
    # 把 u 代入 F^{-1} / plug u into F^{-1}
}


## ---------------------------------------------------------------------
## (2) 生成 n = 1000 的 Pareto(2, 2) 样本 / Generate n = 1000 samples
## ---------------------------------------------------------------------
set.seed(2026)
# 设种子使结果可复现 / set a seed so the results are reproducible

n = 1000
# n = 样本量 / sample size
a = 2
b = 2
# Pareto(2, 2) 的两个参数 / the two parameters of Pareto(2, 2)

x = rpareto(n, a, b)
# 生成 1000 个 Pareto(2, 2) 随机数 / generate 1000 Pareto(2, 2) values

cat("\n---------- (2) Pareto(2, 2) 样本前 10 个 / first 10 values ----------\n")
print(head(x, 10))
cat("\n样本最小值 / sample minimum (should be >= b = 2):\n")
print(min(x))
# Pareto 的支撑集是 [b, Inf)，所以最小值一定不小于 b。
# The support of the Pareto is [b, Inf), so the minimum can never be below b.


## ---------------------------------------------------------------------
## (3) 直方图 + 理论密度 / Histogram with the true density overlaid
## ---------------------------------------------------------------------
# Pareto(a, b) 的密度函数 / density of the Pareto(a, b) distribution:
#     f(x) = a * b^a / x^(a+1),   x >= b
# 本题 a = b = 2：
#     f(x) = 2 * 2^2 / x^3 = 8 / x^3,   x >= 2
dpareto = function(x, a, b)
# Pareto(a, b) 的密度函数 / density of the Pareto(a, b) distribution.
{
    ifelse(x >= b, a * b^a / x^(a + 1), 0)
    # x < b 时密度为 0 / the density is 0 below the support boundary
}

jpeg("fig_ex1_pareto.jpeg", height = 800, width = 800, quality = 100)
# 打开绘图设备，把图保存到 fig_ex1_pareto.jpeg。
# Open a graphics device saving to fig_ex1_pareto.jpeg.

# Pareto 的尾部很重（样本最大值可达 60 以上），画出来会把主体压扁，
# 所以只把横轴显示到 x = 20；分箱仍覆盖全部数据以保证密度正确归一。
# The Pareto tail is heavy, so the x-axis is limited to 20 for readability
# while the breaks still cover the whole data so the density stays normalised.
xmax = 20
hist(x, prob = TRUE, breaks = seq(0, ceiling(max(x)), 0.25),
     xlim = c(0, xmax), ylim = c(0, 1.1),
     main = "Pareto(2, 2) sample (n = 1000)", xlab = "x", ylab = "density")
# prob = TRUE 表示纵轴是密度而不是频数 / prob = TRUE puts density on the y-axis

grid = seq(b, xmax, length = 500)
# 画理论曲线用的网格（从支撑下界 b 开始）/ grid for the theoretical curve
lines(grid, dpareto(grid, a, b), lwd = 3, col = "red")
# 叠加理论密度曲线 f(x) = 8 / x^3 / overlay the theoretical density
legend("topright", legend = c("histogram of sample", "Pareto(2,2) density"),
       lwd = c(NA, 3), col = c(NA, "red"), bty = "n")

dev.off()
# 关闭设备（保存图片）/ close the device (saves the figure)


## =====================================================================
## 第 2 题：离散型随机变量 / Problem 2: a discrete random variable
## 分布律 / probability mass function:
##      x     = 0    1    2    3    4
##      p(x)  = 0.1  0.2  0.2  0.2  0.3
## =====================================================================

xv = 0:4
# xv = 取值 / the possible values of X
p  = c(0.1, 0.2, 0.2, 0.2, 0.3)
# p = 对应的概率 / the corresponding probabilities
n  = 1000
# n = 样本量 / sample size

Fk = cumsum(p)
# Fk = 累积概率（分布函数在这些点上的取值）/ cumulative probabilities
cat("\n---------- (2.1) 累积概率 F(x) / cumulative probabilities ----------\n")
print(Fk)


## ---------------------------------------------------------------------
## (1) 逆变换法 / Inverse transform method
## ---------------------------------------------------------------------
# 原理：抽 u ~ U(0,1)，取满足 F(x_k) >= u 的最小的那个 x_k。
# Idea: draw u ~ U(0,1) and take the smallest x_k with F(x_k) >= u.
# 等价写法：x = xv[ (Fk < u 的个数) + 1 ]。
# Equivalent: x = xv[ (number of Fk strictly below u) + 1 ]。
#
# 这里用 outer() + colSums() 一次性处理 n 个 u，避免显式循环：
# outer(Fk, u, "<") 是 5 x n 的逻辑矩阵，第 j 行第 i 列表示 Fk[j] < u[i]；
# colSums 对每一列求和 = 该 u[i] 之下有多少个累积概率，正好是分档下标。
# The code below vectorises over all n uniforms at once using outer()/colSums().
rdiscrete.inv = function(n, xv, p)
# 用逆变换法生成 n 个服从分布律 (xv, p) 的样本。
# Generate n samples from the distribution (xv, p) by the inverse transform.
{
    u  = runif(n)
    # n 个 [0, 1) 均匀随机数 / n uniforms in [0, 1)
    Fk = cumsum(p)
    # 累积概率 / cumulative probabilities
    xv[colSums(outer(Fk, u, "<")) + 1]
    # 落在哪个区间就取哪个 xv / pick the xv whose interval contains u
}

set.seed(2026)
x = rdiscrete.inv(n, xv, p)
# 逆变换法生成的 1000 个样本 / 1000 samples generated by inverse transform

cat("\n---------- (2.1) 逆变换法样本前 20 个 / first 20 values ----------\n")
print(head(x, 20))


## ---------------------------------------------------------------------
## (2) 用 sample() 函数 / Using the sample() function
## ---------------------------------------------------------------------
set.seed(2026)
xs = sample(xv, size = n, replace = TRUE, prob = p)
# xv   = 从这些取值里抽 / draw from these values
# size = n 抽多少次 / how many draws
# replace = TRUE 有放回 / sampling with replacement
# prob = p 每个取值的概率 / the probability of each value

cat("\n---------- (2.2) sample() 样本前 20 个 / first 20 values ----------\n")
print(head(xs, 20))


## ---------------------------------------------------------------------
## (3) 频数表：理论概率 vs 经验概率 / Frequency table: theory vs empirical
## ---------------------------------------------------------------------
# factor(..., levels = xv) 保证 0..4 每一档都出现在表里（哪怕频数为 0）。
# factor(..., levels = xv) keeps every value 0..4 in the table.
tab1 = table(factor(x,  levels = xv)) / n
# 逆变换法的经验频率 / empirical frequencies from the inverse transform
tab2 = table(factor(xs, levels = xv)) / n
# sample() 法的经验频率 / empirical frequencies from sample()

se = sqrt(p * (1 - p) / n)
# 经验频率的近似标准误 / approximate standard error of the empirical frequency

res = rbind(theory             = p,
            inverse.transform  = as.numeric(tab1),
            sample.function    = as.numeric(tab2),
            se                 = se)
colnames(res) = paste0("x=", xv)
# 行名用英文，避免不同控制台编码下中文列名乱码。
# Row labels are kept in ASCII so the table prints correctly everywhere.

cat("\n---------- (2.3) 理论概率 vs 经验概率 / theory vs empirical ----------\n")
print(round(res, 4))

cat("\n---------- (2.3) 卡方拟合优度检验 / chi-square goodness-of-fit ----------\n")
print(chisq.test(table(factor(x,  levels = xv)), p = p))
print(chisq.test(table(factor(xs, levels = xv)), p = p))
# p 值很大说明样本与理论分布没有显著差异。
# A large p-value means the sample does not differ significantly from theory.


## =====================================================================
## 第 3 题：Beta(3, 2) 接受-拒绝法 / Problem 3: acceptance-rejection
## 目标密度 / target density:
##      f(x) = x^2 (1-x) / B(3,2) = 12 x^2 (1-x),   0 < x < 1
## =====================================================================

## ---------------------------------------------------------------------
## 准备工作：确定建议分布与常数 M / Set up the proposal and the constant M
## ---------------------------------------------------------------------
# 建议分布取 (0,1) 上的均匀分布 g(x) = 1（与 Ch13_AR.r 的做法一致）。
# The proposal is Uniform(0,1), i.e. g(x) = 1, as in Ch13_AR.r.
#
# 因为 f(x)/g(x) = 12 x^2 (1-x) 在 x = 2/3 处取最大值：
#      d/dx [x^2 (1-x)] = 2x(1-x) - x^2 = 2x - 3x^2 = 0  =>  x = 2/3
#      max x^2 (1-x) = (4/9)(1/3) = 4/27
# 所以 / hence
#      M = max f(x) = 12 * 4/27 = 16/9 ~= 1.7778
# 接受率 / acceptance rate = 1/M = 9/16 = 0.5625
M = 16 / 9
# M = 上界常数 / the bounding constant

## ---------------------------------------------------------------------
## (1) 生成样本量为 1000 的 Beta(3, 2) 样本 / Generate n = 1000 samples
## ---------------------------------------------------------------------
rbeta.AR = function(n)
# 用接受-拒绝法生成 n 个 Beta(3, 2) 随机数，返回样本与总试验次数。
# Acceptance-rejection generator for Beta(3, 2); returns the sample and the
# total number of candidate draws.
{
    k = 0
    # k = 已接受的个数 / number of accepted values
    j = 0
    # j = 总共抽取的候选数 / total number of candidate draws
    y = numeric(n)
    # 存放接受值的向量 / vector holding the accepted values

    while (k < n)
    # 一直抽，直到接受满 n 个 / keep going until n values are accepted
    {
        u = runif(1)
        # 均匀随机数 u，用来做接受判断 / used in the acceptance test
        j = j + 1
        # 候选数加一 / one more candidate
        x = runif(1)
        # 从建议分布 U(0,1) 抽一个候选值 / draw a candidate from U(0,1)

        if (x^2 * (1 - x) > (4 / 27) * u)
        # 接受判据 / acceptance test:
        #   u <= f(x)/M = 12x^2(1-x) / (16/9) = (27/4) x^2 (1-x)
        #   两边同乘 4/27 即得 x^2(1-x) > (4/27) u
        #   which rearranges to x^2 (1-x) > (4/27) u
        {
            k = k + 1
            # 接受一个 / accept one value
            y[k] = x
            # 存入结果 / store it
        }
    }
    list(y = y, j = j)
    # 一并返回总试验次数，便于计算接受率
    # also return j so the acceptance rate can be computed
}

set.seed(2026)
out = rbeta.AR(1000)
y = out$y
# 1000 个 Beta(3, 2) 样本 / 1000 Beta(3, 2) samples

cat("\n---------- (3.1) Beta(3,2) 样本前 10 个 / first 10 values ----------\n")
print(head(y, 10))
cat("\n总候选数 j / total candidates  =", out$j,
    "\n接受率 n/j / acceptance rate   =", round(1000 / out$j, 4),
    "\n理论接受率 9/16 / theory       =", round(9 / 16, 4), "\n")

cat("\n---------- (3.2) 样本均值与方差 / sample mean and variance ----------\n")
cat("sample mean =", round(mean(y), 4),
    "   theory E[X] = 3/5 =", round(3 / 5, 4), "\n")
cat("sample var  =", round(var(y), 4),
    "   theory Var  = 1/25 =", round(1 / 25, 4), "\n")
# Beta(a,b) 的均值 a/(a+b) = 3/5，方差 ab/((a+b)^2 (a+b+1)) = 6/(25*6) = 1/25。


## ---------------------------------------------------------------------
## 经验分位数 vs 理论分位数 / Empirical vs theoretical quantiles
## ---------------------------------------------------------------------
pseq = seq(0.1, 0.9, 0.1)
# 0.1 到 0.9 的概率序列 / a sequence of probabilities
Qhat = quantile(y, pseq)
# 样本的经验分位数 / empirical quantiles of the sample
Q    = qbeta(pseq, 3, 2)
# Beta(3, 2) 的理论分位数 / theoretical quantiles
se   = sqrt(pseq * (1 - pseq) / (1000 * dbeta(Q, 3, 2)))
# 经验分位数的近似标准误 / approximate standard error of the quantiles
qt = rbind(empirical = Qhat, theory = Q, se = se)
colnames(qt) = paste0("p=", pseq)
cat("\n---------- (3.2) 经验分位数 vs 理论分位数 / quantile comparison ----------\n")
print(round(qt, 4))


## ---------------------------------------------------------------------
## (2) 直方图 + 理论密度 / Histogram with the Beta(3,2) density
## ---------------------------------------------------------------------
jpeg("fig_ex3_beta.jpeg", height = 800, width = 800, quality = 100)
# 打开绘图设备 / open the graphics device
hist(y, prob = TRUE, breaks = 40, xlim = c(0, 1), ylim = c(0, 1.9),
     main = "Beta(3, 2) sample by acceptance-rejection (n = 1000)",
     xlab = "x", ylab = "density")
# 样本的密度直方图 / density histogram of the sample
grid = seq(0, 1, length = 500)
lines(grid, dbeta(grid, 3, 2), lwd = 3, col = "red")
# 叠加理论密度 dbeta(x, 3, 2) = 12 x^2 (1-x) / overlay the theoretical density
legend("topleft", legend = c("histogram of sample", "Beta(3,2) density"),
       lwd = c(NA, 3), col = c(NA, "red"), bty = "n")
dev.off()
# 关闭设备（保存图片）/ close the device


## =====================================================================
## 第 4 题：对数正态分布 LN(mu, sigma^2) 变换法
## Problem 4: the log-normal distribution by the transformation method
## =====================================================================

## ---------------------------------------------------------------------
## (1) 相关 R 函数 / The relevant R function
## ---------------------------------------------------------------------
# 原理 / Idea:
# 若 Z ~ N(mu, sigma^2)，则 X = exp(Z) ~ LN(mu, sigma^2)。
# If Z ~ N(mu, sigma^2) then X = exp(Z) ~ LN(mu, sigma^2).
# 也就是说：先产生正态随机数，再做指数变换，就得到对数正态随机数。
# So: generate a normal variate and apply the exponential transformation.
#
# （也可以用逆变换法：X = exp(mu + sigma * qnorm(u))，u ~ U(0,1)，
#   下面函数末尾注释里给出了这一等价写法。）
# (An equivalent inverse-transform version is given in a comment below.)
rlnorm.trans = function(n, mu, sigma)
# 用变换法生成 n 个 LN(mu, sigma^2) 随机样本。
# Generate n LN(mu, sigma^2) samples by the transformation method.
{
    Z = rnorm(n, mean = mu, sd = sigma)
    # 第一步：正态随机数 Z ~ N(mu, sigma^2) / step 1: normal variates
    exp(Z)
    # 第二步：指数变换 X = exp(Z) / step 2: the exponential transformation
    # 等价写法 / equivalent version:
    #   exp(mu + sigma * qnorm(runif(n)))
}


## ---------------------------------------------------------------------
## (2) 生成 n = 1000 的 LN(0, 1) 样本 / Generate n = 1000 LN(0,1) samples
## ---------------------------------------------------------------------
set.seed(2026)
n     = 1000
mu    = 0
sigma = 1
# LN(0, 1) 的两个参数 / the parameters of LN(0, 1)

x = rlnorm.trans(n, mu, sigma)
# 生成 1000 个 LN(0, 1) 随机数 / generate 1000 LN(0, 1) values

cat("\n---------- (4.2) LN(0,1) 样本前 10 个 / first 10 values ----------\n")
print(head(x, 10))

cat("\n---------- (4.2) 样本均值与方差 / sample mean and variance ----------\n")
cat("sample mean =", round(mean(x), 4),
    "   theory E[X]   = exp(mu + sigma^2/2)      =", round(exp(mu + sigma^2 / 2), 4), "\n")
cat("sample var  =", round(var(x), 4),
    "   theory Var[X] = (exp(sigma^2)-1)*exp(2mu+sigma^2) =",
    round((exp(sigma^2) - 1) * exp(2 * mu + sigma^2), 4), "\n")
# 对数正态的矩：E[X] = exp(mu + sigma^2/2)，
# Var[X] = (exp(sigma^2) - 1) * exp(2*mu + sigma^2)。


## ---------------------------------------------------------------------
## (3) 直方图 + 密度曲线 / Histogram with the log-normal density
## ---------------------------------------------------------------------
# LN(mu, sigma^2) 的密度 / density of LN(mu, sigma^2):
#     f(x) = 1/(x * sigma * sqrt(2*pi)) * exp( -(log x - mu)^2 / (2 sigma^2) ),  x > 0
# R 里就是 dlnorm(x, meanlog = mu, sdlog = sigma)。
# In R this is dlnorm(x, meanlog = mu, sdlog = sigma).

jpeg("fig_ex4_lnorm.jpeg", height = 800, width = 800, quality = 100)
# 打开绘图设备 / open the graphics device
xmax = 12
# 对数正态右尾很长，横轴只显示到 12 / limit the x-axis because the tail is long
hist(x, prob = TRUE, breaks = seq(0, ceiling(max(x)), 0.25),
     xlim = c(0, xmax), ylim = c(0, 0.7),
     main = "Log-normal LN(0, 1) sample by transformation (n = 1000)",
     xlab = "x", ylab = "density")
# 样本的密度直方图 / density histogram

grid = seq(0.001, xmax, length = 500)
lines(grid, dlnorm(grid, meanlog = mu, sdlog = sigma), lwd = 3, col = "red")
# 叠加理论密度曲线（提示里提到的 dlnorm）/ overlay the theoretical density
legend("topright", legend = c("histogram of sample", "LN(0,1) density"),
       lwd = c(NA, 3), col = c(NA, "red"), bty = "n")
dev.off()
# 关闭设备（保存图片）/ close the device


## ---------------------------------------------------------------------
## 附：与 R 自带的 rlnorm 对照 / Cross-check against the built-in rlnorm
## ---------------------------------------------------------------------
set.seed(2026)
xb = rlnorm(n, meanlog = mu, sdlog = sigma)
# R 自带函数生成的同分布样本 / samples from the built-in generator
cat("\n---------- 附：均值/方差对照 / cross-check with rlnorm ----------\n")
cat("rlnorm.trans : mean =", round(mean(x), 4), " var =", round(var(x), 4), "\n")
cat("rlnorm       : mean =", round(mean(xb), 4), " var =", round(var(xb), 4), "\n")
# 两者应当接近，说明自写函数正确。
# The two should be close, confirming the hand-written function.


## =====================================================================
## 第 5 题：一维混合正态分布 / Problem 5: 1-D normal mixture
##      p * N(0, 1) + (1 - p) * N(3, 1),   p = 0.1, 0.3, 0.5, 0.7, 0.9
## 对每个 p 各生成 n = 1000 个随机样本。
## Generate n = 1000 samples for each value of p.
## =====================================================================

rmixnorm1d = function(n, p, mu1, sigma1, mu2, sigma2)
# 从 p * N(mu1, sigma1^2) + (1-p) * N(mu2, sigma2^2) 生成 n 个样本。
# Generate n samples from p*N(mu1,sigma1^2) + (1-p)*N(mu2,sigma2^2).
{
    z1 = rnorm(n, mean = mu1, sd = sigma1)
    # 第 1 个分量的 n 个候选值 / n candidates from component 1
    z2 = rnorm(n, mean = mu2, sd = sigma2)
    # 第 2 个分量的 n 个候选值 / n candidates from component 2
    k  = rbinom(n, size = 1, prob = p)
    # 分量指示变量：取 1 的概率为 p / component indicator, P(k = 1) = p

    k * z1 + (1 - k) * z2
    # 一维时两个向量长度都是 n，直接逐元素相乘相加即可完成选择，无需循环。
    # In the 1-D case the three vectors all have length n, so the weighted sum
    # selects element-wise: k = 1 keeps z1, k = 0 keeps z2.
}

dmixnorm1d = function(x, p, mu1, sigma1, mu2, sigma2)
# 混合分布的密度函数 / density of the mixture:
#     f(x) = p * phi(x; mu1, sigma1) + (1-p) * phi(x; mu2, sigma2)
{
    p * dnorm(x, mu1, sigma1) + (1 - p) * dnorm(x, mu2, sigma2)
    # dnorm 的参数是标准差（不是方差）/ dnorm takes the standard deviation
}


## ---------------------------------------------------------------------
## 生成 5 组样本并对照理论矩 / Generate the five samples, compare moments
## ---------------------------------------------------------------------
n      = 1000
pseq   = c(0.1, 0.3, 0.5, 0.7, 0.9)
# pseq = 题目要求的 5 个混合比例 / the five mixing proportions
mu1    = 0
sigma1 = 1
mu2    = 3
sigma2 = 1
# 两个分量分别是 N(0, 1) 与 N(3, 1) / the two components

set.seed(2026)
xlist = vector("list", length(pseq))
# 存放 5 组样本的列表 / a list holding the five samples

res = matrix(NA, nrow = length(pseq), ncol = 5)
colnames(res) = c("p", "mean.sample", "var.sample", "mean.theory", "var.theory")
rownames(res) = paste0("p=", pseq)

for (i in seq_along(pseq))
# 对每个 p 各生成一组样本 / generate one sample for each p
{
    p = pseq[i]
    x = rmixnorm1d(n, p, mu1, sigma1, mu2, sigma2)
    # 生成 1000 个混合正态随机数 / 1000 mixture normal variates
    xlist[[i]] = x

    res[i, ] = c(p,
                 mean(x),
                 var(x),
                 p * mu1 + (1 - p) * mu2,
                 p * sigma1^2 + (1 - p) * sigma2^2 +
                     p * (1 - p) * (mu1 - mu2)^2)
    # 理论矩（全期望 / 全协方差公式）:
    # Theoretical moments (law of total expectation / total variance):
    #     E[X]   = p * mu1 + (1-p) * mu2
    #     Var[X] = p * sigma1^2 + (1-p) * sigma2^2 + p(1-p)(mu1-mu2)^2
    # 本题即 E[X] = 3(1-p)，Var[X] = 1 + 9p(1-p)。
    # Here: E[X] = 3(1-p) and Var[X] = 1 + 9p(1-p).
}

cat("\n---------- (5) 样本矩 vs 理论矩 / sample vs theoretical moments ----------\n")
print(round(res, 4))
# 可以看到样本均值随 p 递减（3 -> 0.3），方差在 p = 0.5 处最大（双峰最明显）。
# The sample mean decreases with p, while the variance peaks at p = 0.5 where
# the two modes are most balanced (the distribution is most spread out).


## ---------------------------------------------------------------------
## 图形：5 个 p 的直方图 + 理论密度，以及核密度叠加
## Figures: histograms with the theoretical density for each p, plus all
##          five kernel density estimates overlaid.
## ---------------------------------------------------------------------
jpeg("fig_ex5_mix1d.jpeg", height = 1600, width = 1600, quality = 100)
# 打开绘图设备 / open the graphics device
par(mfrow = c(2, 3))
# 2 行 3 列共 6 个面板（5 个 p + 1 个叠加对比）
# A 2 x 3 grid: five panels for the p values plus one overlay panel

xlim5 = c(-4, 7)
ylim5 = c(0, 0.45)
# 两个分量分别在 0 和 3 附近，横轴取 -4 到 7 足够
# The components sit near 0 and 3, so [-4, 7] covers the range comfortably
grid5 = seq(xlim5[1], xlim5[2], length = 500)
# 画理论曲线用的网格 / grid for the theoretical curves

for (i in seq_along(pseq))
{
    p = pseq[i]
    hist(xlist[[i]], prob = TRUE, breaks = seq(xlim5[1], xlim5[2], 0.25),
         xlim = xlim5, ylim = ylim5,
         main = paste("Mixture p =", p), xlab = "x", ylab = "density")
    # 样本的密度直方图 / density histogram of the sample
    lines(grid5, dmixnorm1d(grid5, p, mu1, sigma1, mu2, sigma2),
          lwd = 3, col = "red")
    # 叠加理论混合密度曲线 / overlay the theoretical mixture density
}

plot(density(xlist[[1]]), xlim = xlim5, ylim = ylim5, lwd = 2,
     main = "All p (kernel densities)", xlab = "x", ylab = "density")
# 第 6 个面板：先画 p = 0.1 的核密度 / start the overlay panel with p = 0.1
for (i in 2:length(pseq))
    lines(density(xlist[[i]]), lwd = 2, col = i)
# 再依次叠加其余 4 条核密度曲线 / add the remaining four KDE curves
legend("topright", legend = paste("p =", pseq), col = 1:5, lwd = 2,
       bty = "n", cex = 0.85)

dev.off()
# 关闭设备（保存图片）/ close the device


## =====================================================================
## 第 6 题：三维多元正态的三种分解生成法 / Problem 6
## Three decomposition methods for a 3-dimensional multivariate normal
## 均值向量 / mean vector:  mu = (0, 1, 2)
## 协方差矩阵 / covariance matrix:
##      [ 1.0  -0.5   0.5 ]
##      [-0.5   1.0  -0.5 ]
##      [ 0.5  -0.5   1.0 ]
## 用三种分解法各生成 n = 200 个观测，并用 pairs() 画散点图矩阵。
## Generate n = 200 observations with each method and draw scatterplot
## matrices with pairs().
## =====================================================================

n  = 200
# n = 观测个数 / number of observations
mu = c(0, 1, 2)
# mu = 均值向量 / the mean vector
Sigma = matrix(c(1.0, -0.5,  0.5,
                 -0.5,  1.0, -0.5,
                  0.5, -0.5,  1.0), nrow = 3, ncol = 3, byrow = TRUE)
# byrow = TRUE 表示按行依次填入，得到的正好是题给的对称矩阵。
# byrow = TRUE fills the matrix row by row, reproducing the given matrix.

cat("\n---------- (6) 协方差矩阵与特征值 / Sigma and its eigenvalues ----------\n")
print(Sigma)
print(eigen(Sigma, symmetric = TRUE)$values)
cat("det(Sigma) =", round(det(Sigma), 4), "\n")
# 特征值为 2, 0.5, 0.5，全部为正 => Sigma 正定，三种分解都能用。
# Eigenvalues are 2, 0.5, 0.5, all positive, so Sigma is positive definite and
# every one of the three decompositions is valid.


## ---------------------------------------------------------------------
## 方法 1：谱分解（特征分解）/ Method 1: spectral (eigen) decomposition
## ---------------------------------------------------------------------
rmvn.eigen = function(n, mu, Sigma)
# 用谱分解法从 MVN(mu, Sigma) 生成 n 个随机向量。
# Generate n vectors from MVN(mu, Sigma) by spectral decomposition.
{
    d  = length(mu)
    # d = 维数 / dimension
    ev = eigen(Sigma, symmetric = TRUE)
    # 对称矩阵的特征分解 / eigendecomposition of a symmetric matrix
    lambda = ev$values
    # 特征值 / eigenvalues
    V = ev$vectors
    # 特征向量 / eigenvectors
    R = V %*% diag(sqrt(lambda)) %*% t(V)
    # R = V diag(sqrt(lambda)) V' 是 Sigma 的矩阵平方根（R %*% R = Sigma）
    # R is a matrix square root of Sigma, i.e. R %*% R = Sigma

    Z = matrix(rnorm(n * d), nrow = n, ncol = d)
    # n 行 d 列的标准正态随机数矩阵 / n x d standard normal matrix
    Z %*% R + matrix(mu, n, d, byrow = TRUE)
    # 变换后协方差为 Sigma，再按行加均值 mu / transform then add the mean
}


## ---------------------------------------------------------------------
## 方法 2：奇异值分解 SVD / Method 2: singular value decomposition
## ---------------------------------------------------------------------
rmvn.svd = function(n, mu, Sigma)
# 用 SVD 从 MVN(mu, Sigma) 生成 n 个随机向量。
# Generate n vectors from MVN(mu, Sigma) by SVD.
{
    d = length(mu)
    S = svd(Sigma)
    # Sigma = S$u %*% diag(S$d) %*% t(S$v) / the singular value decomposition
    R = S$u %*% diag(sqrt(S$d)) %*% t(S$v)
    # R 是 Sigma 的另一个矩阵平方根（对称正定时与谱分解的 R 相同）
    # Another matrix square root of Sigma; for a symmetric positive definite
    # Sigma it coincides numerically with the spectral one.

    Z = matrix(rnorm(n * d), nrow = n, ncol = d)
    Z %*% R + matrix(mu, n, d, byrow = TRUE)
}


## ---------------------------------------------------------------------
## 方法 3：Choleski 分解 / Method 3: Choleski decomposition
## ---------------------------------------------------------------------
rmvn.Choleski = function(n, mu, Sigma)
# 用 Choleski 分解从 MVN(mu, Sigma) 生成 n 个随机向量。
# Generate n vectors from MVN(mu, Sigma) by Choleski decomposition.
{
    d = length(mu)
    Q = chol(Sigma)
    # Q 是上三角因子，满足 t(Q) %*% Q = Sigma。
    # Q is the upper-triangular Choleski factor with t(Q) %*% Q = Sigma.

    Z = matrix(rnorm(n * d), nrow = n, ncol = d)
    Z %*% Q + matrix(mu, n, d, byrow = TRUE)
}


## ---------------------------------------------------------------------
## 三种方法各生成 200 个观测 / Generate 200 observations per method
## ---------------------------------------------------------------------
set.seed(2026)
X.eigen = rmvn.eigen(n, mu, Sigma)
# 方法 1 的样本 / sample from method 1
set.seed(2026)
X.svd = rmvn.svd(n, mu, Sigma)
# 方法 2 的样本 / sample from method 2
set.seed(2026)
X.chol = rmvn.Choleski(n, mu, Sigma)
# 方法 3 的样本 / sample from method 3

cat("\n---------- (6) 三种方法的样本矩 / sample moments of the three methods ----------\n")
stat = rbind(eigen    = c(apply(X.eigen, 2, mean), as.vector(var(X.eigen))),
             svd      = c(apply(X.svd,   2, mean), as.vector(var(X.svd))),
             choleski = c(apply(X.chol,  2, mean), as.vector(var(X.chol))))
colnames(stat) = c("mean.1", "mean.2", "mean.3",
                   "S11", "S21", "S31", "S12", "S22", "S32", "S13", "S23", "S33")
# var(X) 是 3x3 矩阵，as.vector 按【列优先】拉直，所以是 S11,S21,S31,S12,...
# as.vector() flattens column-major, hence the ordering S11, S21, S31, S12, ...
print(round(stat, 4))

cat("\n理论均值向量 / theoretical mean vector:\n")
print(mu)
cat("\n理论协方差矩阵 / theoretical covariance matrix:\n")
print(Sigma)
# 样本均值应接近 (0, 1, 2)，样本协方差矩阵应接近 Sigma。
# The sample means should be near (0, 1, 2) and the sample covariances near Sigma.


## ---------------------------------------------------------------------
## 用 pairs() 画三个散点图矩阵 / Three scatterplot matrices via pairs()
## ---------------------------------------------------------------------
jpeg("fig_ex6_eigen.jpeg", height = 1000, width = 1000, quality = 100)
pairs(X.eigen, pch = 20, cex = 0.7,
      main = "MVN(3), n = 200 -- spectral decomposition")
# 谱分解法样本的散点图矩阵 / scatterplot matrix, spectral method
dev.off()

jpeg("fig_ex6_svd.jpeg", height = 1000, width = 1000, quality = 100)
pairs(X.svd, pch = 20, cex = 0.7,
      main = "MVN(3), n = 200 -- SVD")
# SVD 法样本的散点图矩阵 / scatterplot matrix, SVD method
dev.off()

jpeg("fig_ex6_chol.jpeg", height = 1000, width = 1000, quality = 100)
pairs(X.chol, pch = 20, cex = 0.7,
      main = "MVN(3), n = 200 -- Choleski")
# Choleski 分解法样本的散点图矩阵 / scatterplot matrix, Choleski method
dev.off()

cat("\n---------- (6) 三种方法样本是否相同 / are the samples identical? ----------\n")
cat("max |X.eigen - X.svd|      =", max(abs(X.eigen - X.svd)), "\n")
cat("max |X.eigen - X.chol|     =", max(abs(X.eigen - X.chol)), "\n")
# 对称正定矩阵的谱分解与 SVD 给出同一个矩阵平方根，所以前两者完全一样；
# Choleski 用的是另一个（上三角）平方根，样本不同但分布完全相同。
# For a symmetric positive definite Sigma the spectral and SVD square roots
# coincide, so those two samples agree exactly; Choleski uses a different
# (triangular) square root, giving a different but identically distributed
# sample.
