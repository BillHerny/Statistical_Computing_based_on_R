## =====================================================================
## 第1章 课堂实践 / Chapter 1 Lecture Practice
## 题目：混合正态分布 / Problem: mixture of two multivariate normals
##       p * N(mu1, Sigma1) + (1-p) * N(mu2, Sigma2)
## (1) 三种不使用循环命令的
## R 实现，从该混合分布生成 n 个随机样本；
##     Three loop-free R implementations generating n samples from the mixture.
## (2) 取 p=0.8, mu1=mu2=(0,0)', Sigma1=I, Sigma2=[[2,.5],[.5,2]]，
##     生成 n=10000 个样本，计算样本均值向量与样本方差矩阵。
## =====================================================================


## ---------------------------------------------------------------------
## 公共工具：单个多元正态的 Choleski 生成器
## Common helper: Choleski generator for a single MVN(mu, Sigma)
## ---------------------------------------------------------------------
rmvn.chol = function(n, mu, Sigma)
# 生成 n 个来自 MVN(mu, Sigma) 的样本，全程不用循环。
# Generate n samples from MVN(mu, Sigma); no loop is used anywhere.
{
    d = length(mu)
    # d = 维数 / dimension of the distribution
    if (n <= 0)
        # 当 n=0（某个分量一个样本也没抽到）时，直接返回 0 行矩阵。
        # When n=0 (a component gets no observation) return an empty 0-row matrix,
        # so that the matrix products below stay well-defined.
        return(matrix(0, 0, d))

    Z = matrix(rnorm(n * d), n, d)
    # n 行 d 列的标准正态随机数矩阵。
    # n x d matrix of independent standard normal values.

    Z %*% chol(Sigma) + matrix(mu, n, d, byrow = TRUE)
    # Q = chol(Sigma) 是上三角 Choleski 因子，满足 t(Q) %*% Q = Sigma，
    # 所以 Z %*% Q 的协方差就是 Sigma；再按行加上均值 mu。
    # 写法与 Ch15_MNorm.r 中 rmvn.Choleski 完全一致。
    # Q = chol(Sigma) is the upper-triangular factor with t(Q) %*% Q = Sigma,
    # hence Z %*% Q has covariance Sigma; adding mu row-wise gives MVN(mu, Sigma).
}


## =====================================================================
## (1) 三种不使用循环的实现 / Three loop-free implementations
## =====================================================================

## ---------------------------------------------------------------------
## 代码1：指示变量逐元素选择法 / Indicator (element-wise) selection
## ---------------------------------------------------------------------
rmixnorm1 = function(n, p, mu1, Sigma1, mu2, Sigma2)
# 思路：对两个分量各生成 n 个完整候选样本，再用 0/1 指示向量逐行挑选。
# Idea: draw n candidates from EACH component, then pick row by row with a
#       0/1 indicator vector.
{
    X1 = rmvn.chol(n, mu1, Sigma1)
    # 第 1 个分量的 n 个候选样本 / n candidates from component 1
    X2 = rmvn.chol(n, mu2, Sigma2)
    # 第 2 个分量的 n 个候选样本 / n candidates from component 2

    k = rbinom(n, size = 1, prob = p)
    # 长度 n 的 0/1 向量：1 的概率为 p（即 Bernoulli(p) 分量指示）。
    # Length-n 0/1 vector, P(k=1)=p, i.e. the Bernoulli component indicator.

    X1 * k + X2 * (1 - k)
    # 关键：R 的“向量 × 矩阵”按【列优先】循环 (column-major recycling)。
    # 长度为 n 的 k 会被整体重复 d 次，正好使第 i 行的 d 个元素都乘以 k[i]，
    # 于是 (X1*k)[i,] = k[i]*X1[i,]，(X2*(1-k))[i,] = (1-k[i])*X2[i,]，
    # 两式相加即“第 i 个观测按指示选中某一个分量”，全程无循环。
    # Key: R recycles k (length n) column-major, so every column of X1 is
    # scaled by the same k; row i therefore keeps X1[i,] or X2[i,] according
    # to k[i] — a row-wise selection with no explicit loop.
}


## ---------------------------------------------------------------------
## 代码2：分组抽样 + 合并打乱法 / Block sampling, then permute
## ---------------------------------------------------------------------
rmixnorm2 = function(n, p, mu1, Sigma1, mu2, Sigma2)
# 思路：先抽“属于第 1 个分量的个数” n1 ~ Binomial(n, p)，两组各自一次性生成，
#       rbind 合并后用 sample() 打乱行顺序（对应 Ch15_MNorm.r 的 loc.mix）。
# Idea: draw the group size n1 ~ Binomial(n, p) first, generate the two blocks
#       in one call each, rbind them, then shuffle the rows with sample().
{
    n1 = rbinom(1, size = n, prob = p)
    # 只需抽一个数：第 1 个分量贡献的样本个数 / one draw for the group size
    n2 = n - n1
    # 其余样本来自第 2 个分量 / the rest come from component 2

    X1 = rmvn.chol(n1, mu1, Sigma1)
    X2 = rmvn.chol(n2, mu2, Sigma2)

    X = rbind(X1, X2)
    # 两组按行合并 / stack the two blocks by rows

    X[sample(n), , drop = FALSE]
    # 随机打乱行顺序，使样本顺序与分量无关。
    # Shuffle the row order so the output carries no component ordering.
}


## ---------------------------------------------------------------------
## 代码3：分量编号 + 索引赋值法 / Component labels + index assignment
## ---------------------------------------------------------------------
rmixnorm3 = function(n, p, mu1, Sigma1, mu2, Sigma2)
# 思路：用 sample() 为每个观测抽分量编号 k_i，再用 which() 取出两组的行号，
#       整块向量化地做变换与赋值，同样不含循环。
# Idea: draw a component label k_i for every observation with sample(), get the
#       two groups of row indices via which(), then transform and assign whole
#       blocks at once.
{
    d = length(mu1)

    k = sample(1:2, size = n, replace = TRUE, prob = c(p, 1 - p))
    # 每个观测的分量编号，取值 1/2 / component label of each observation

    Z = matrix(rnorm(n * d), n, d)
    # 只需一组标准正态随机数，两个分量共用（区别在于后面的变换矩阵）。
    # One shared set of standard normals; the difference lies in the factor used.

    X  = matrix(0, n, d)
    # 预分配结果矩阵 / pre-allocate the result

    i1 = which(k == 1)
    i2 = which(k == 2)
    # 两组的行号，which() 是向量化函数，不是循环。
    # Row indices of the two groups; which() is vectorised, not a loop.

    X[i1, ] = Z[i1, , drop = FALSE] %*% chol(Sigma1) +
              matrix(mu1, length(i1), d, byrow = TRUE)
    # 第 1 个分量的那些行整块变换 / transform the block belonging to component 1

    X[i2, ] = Z[i2, , drop = FALSE] %*% chol(Sigma2) +
              matrix(mu2, length(i2), d, byrow = TRUE)
    # 第 2 个分量的那些行整块变换 / transform the block belonging to component 2

    X
    # 返回 n x d 的样本矩阵 / return the n x d sample matrix
}


## =====================================================================
## (2) 数值实验：p=0.8, n=10000 / Numerical experiment
## =====================================================================
p      = 0.8
# p = 第 1 个分量的混合权重 / mixture weight of component 1
mu1    = c(0, 0)
mu2    = c(0, 0)
# 两个均值向量都为零 / both mean vectors are zero
Sigma1 = matrix(c(1, 0, 0, 1), nrow = 2, ncol = 2)
# Sigma1 = I_2（2 阶单位阵）/ identity matrix
Sigma2 = matrix(c(2, 0.5, 0.5, 2), nrow = 2, ncol = 2)
# Sigma2 = [[2, 0.5], [0.5, 2]]
n      = 10000
# n = 样本量 / sample size

set.seed(2026)
# 设置种子以保证结果可复现 / set a seed so the results are reproducible

X = rmixnorm1(n, p, mu1, Sigma1, mu2, Sigma2)
# 用代码1 生成 n=10000 个样本 / generate 10000 samples using code 1

xbar = apply(X, 2, mean)
# 样本均值向量（对每一列求均值）/ sample mean vector (mean of each column)

S = var(X)
# 样本方差矩阵（样本协方差矩阵，分母为 n-1）
# Sample variance matrix (sample covariance matrix, denominator n-1)

cat("\n---------- (2) 样本均值向量 / sample mean vector ----------\n")
print(round(xbar, 4))

cat("\n---------- (2) 样本方差矩阵 / sample covariance matrix ----------\n")
print(round(S, 4))

cat("\n---------- 样本相关系数 / sample correlation ----------\n")
print(round(cor(X), 4))


## ---------------------------------------------------------------------
## 与理论值对照 / Compare with the theoretical values
## ---------------------------------------------------------------------
# 混合分布的矩（全期望 / 全协方差公式）：
# Moments of the mixture (law of total expectation / total covariance):
#   E[X]   = p*mu1 + (1-p)*mu2
#   Cov(X) = p*Sigma1 + (1-p)*Sigma2 + p*(1-p)*(mu1-mu2) %*% t(mu1-mu2)
EX   = p * mu1 + (1 - p) * mu2
CovX = p * Sigma1 + (1 - p) * Sigma2 +
       p * (1 - p) * outer(mu1 - mu2, mu1 - mu2)
# 本题 mu1 = mu2，故 Cov(X) = 0.8*I_2 + 0.2*Sigma2 = [[1.2, 0.1], [0.1, 1.2]]。
# Here mu1 = mu2, so Cov(X) = 0.8*I + 0.2*Sigma2 = [[1.2, 0.1], [0.1, 1.2]].

cat("\n---------- 理论均值向量 / theoretical mean ----------\n")
print(EX)

cat("\n---------- 理论方差矩阵 / theoretical covariance ----------\n")
print(CovX)

cat("\n---------- 样本值与理论值之差 / sample minus theory ----------\n")
print(round(xbar - EX, 4))
print(round(S - CovX, 4))


## ---------------------------------------------------------------------
## 三种代码的一致性检查 / Cross-check the three implementations
## ---------------------------------------------------------------------
# 三种方法消耗随机数的顺序不同，样本不会逐元素相同，但统计量应当一致。
# The three codes consume random numbers in different orders, so the samples
# are not element-wise identical, but the statistics should agree.
set.seed(7); A = rmixnorm1(2000, p, mu1, Sigma1, mu2, Sigma2)
set.seed(7); B = rmixnorm2(2000, p, mu1, Sigma1, mu2, Sigma2)
set.seed(7); C = rmixnorm3(2000, p, mu1, Sigma1, mu2, Sigma2)

M = rbind(method1 = apply(A, 2, mean),
          method2 = apply(B, 2, mean),
          method3 = apply(C, 2, mean))
# 三种方法的样本均值向量（行）/ sample mean vectors of the three methods

V = rbind(method1 = as.vector(var(A)),
          method2 = as.vector(var(B)),
          method3 = as.vector(var(C)))
colnames(V) = c("S11", "S21", "S12", "S22")
# 三种方法的样本方差矩阵拉直成行 / the three sample covariance matrices, flattened

cat("\n---------- 三种方法：样本均值 / means of the three methods ----------\n")
print(round(M, 4))

cat("\n---------- 三种方法：样本方差矩阵 / covariances of the three methods ----------\n")
print(round(V, 4))


## ---------------------------------------------------------------------
## 图形检查 / Graphical check
## ---------------------------------------------------------------------
jpeg("fig_test1.jpeg", height = 800, width = 1600, quality = 100)
# 打开绘图设备，保存到 fig_test1.jpeg / open a device writing to fig_test1.jpeg
par(mfrow = c(1, 2))
# 1 行 2 列的布局 / a 1 x 2 layout

# 左图：散点 + 理论协方差椭圆 / left: scatter plus theoretical covariance ellipse
plot(X, pch = 20, cex = 0.3, col = "grey40",
     xlab = "x1", ylab = "x2", main = "Mixture normal sample (n = 10000)")
# 混合正态样本的散点图 / scatter plot of the mixture sample

E = eigen(CovX)
# CovX 的特征分解 / eigendecomposition of the theoretical covariance
theta = seq(0, 2 * pi, length = 200)
# 单位圆的参数化 / parametrisation of the unit circle
ell = t(E$vectors %*% diag(sqrt(E$values)) %*% rbind(cos(theta), sin(theta)))
# 把单位圆映射成协方差椭圆（半径为 k 个标准差）
# Map the unit circle onto the covariance ellipse (radius = k standard deviations)
for (k in 1:3)
    lines(k * ell, col = "red", lwd = 2, lty = k)
# 画出 1、2、3 倍标准差的椭圆 / draw the 1, 2, 3 sigma ellipses
legend("topright", legend = c("1 sigma", "2 sigma", "3 sigma"),
       col = "red", lwd = 2, lty = 1:3, bty = "n")

# 右图：x1 的边缘密度 vs 理论混合密度 / right: marginal density of x1 vs theory
plot(density(X[, 1]), lwd = 3, main = "Marginal density of x1",
     xlab = "x1", ylim = c(0, 0.35))
# 样本 x1 的核密度估计 / kernel density estimate of x1
g = seq(min(X[, 1]), max(X[, 1]), length = 500)
# 画理论曲线用的网格 / grid for the theoretical curve
lines(g, p * dnorm(g, mu1[1], sqrt(Sigma1[1, 1])) +
         (1 - p) * dnorm(g, mu2[1], sqrt(Sigma2[1, 1])),
      col = "red", lwd = 3, lty = 2)
# 理论边缘密度：p*N(0,1) + (1-p)*N(0,2) 的混合
# Theoretical marginal: the mixture p*N(0,1) + (1-p)*N(0,2)
legend("topright", legend = c("KDE of sample", "theoretical mixture"),
       col = c("black", "red"), lwd = 3, lty = c(1, 2), bty = "n")

dev.off()
# 关闭设备（保存图片）/ close the device (this saves the figure)
