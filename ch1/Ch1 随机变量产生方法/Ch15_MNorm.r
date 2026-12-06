## 例: 多元正态生成(谱分解法) / Example: Multivariate Normal via Spectral Decomposition
# Generate random vectors from a multivariate normal distribution MVN(mu, Sigma).
# 从多元正态分布 MVN(mu, Sigma) 生成随机向量。
# Method: use the eigendecomposition of Sigma as the "square root" R.
# 方法：用 Sigma 的特征分解作为"平方根" R。
rmvn.eigen = function(n, mu, Sigma)
# Function to generate n random vectors from MVN(mu, Sigma) by spectral decomposition.
# 用谱分解法从 MVN(mu, Sigma) 生成 n 个随机向量的函数。
{
    # generate n random vectors from MVN(mu, Sigma) by spectral decomposition
    # 通过谱分解从 MVN(mu, Sigma) 生成 n 个随机向量
    d = length(mu)
    # d = dimension of the distribution.
    # d = 分布的维数。
    ev = eigen(Sigma, symmetric = TRUE)   #r 内置的特征值分解
    # Compute the eigendecomposition of Sigma (symmetric = TRUE for symmetric matrices).
    # 计算 Sigma 的特征分解（symmetric=TRUE 表示矩阵是对称的）。
    lambda = ev$values
    # Eigenvalues.
    # 特征值。
    V = ev$vectors
    # Eigenvectors.
    # 特征向量。
    R = V %*% diag(sqrt(lambda)) %*% t(V)
    # R = V * diag(sqrt(lambda)) * V^T is a "matrix square root" of Sigma (R %*% R = Sigma).
    # R = V * diag(sqrt(lambda)) * V^T 是 Sigma 的"矩阵平方根"（满足 R %*% R = Sigma）。
        
    Z = matrix(rnorm(n*d), nrow = n, ncol = d)
    # Z is an n x d matrix of independent standard normal values.
    # Z 是一个 n 行 d 列的独立标准正态随机数矩阵。
    X = Z %*% R + matrix(mu, n, d, byrow = TRUE)
    # Transform: multiply by R (to get the covariance) then add the mean mu.
    # 变换：乘 R（得到协方差）再加均值 mu。
    # X = Z %*% R + mu gives MVN(mu, Sigma).
    # X = Z %*% R + mu 就得到 MVN(mu, Sigma)。
    X
    # Return the generated sample.
    # 返回生成的样本。
}

# generate the sample mean and covariance parameters
# 生成样本均值与协方差参数
n = 1000
# Sample size.
# 样本量。
mu = c(0, 0)
# Mean vector (2-dimensional).
# 均值向量（二维）。
Sigma = matrix(c(1, 0.9, 0.9, 1), nrow = 2, ncol = 2)
# Covariance matrix with correlation 0.9 between the two variables.
# 协方差矩阵，两个变量之间的相关系数为 0.9。
    
X = rmvn.eigen(n, mu, Sigma)
# Generate the sample using the spectral method.
# 用谱分解法生成样本。
print(apply(X, 2, mean))
# Print the sample mean of each column (should be close to mu).
# 打印每列的样本均值（应接近 mu）。
print(cor(X))
# Print the sample correlation matrix (should be close to 0.9).
# 打印样本相关系数矩阵（应接近 0.9）。
    
jpeg("fig4.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save the plot to fig4.jpeg.
# 打开绘图设备，把图保存到 fig4.jpeg。
plot(X, xlab = "x", ylab = "y", pch = 20)
# Scatter plot of the 2D sample.
# 画二维样本的散点图。
dev.off()
# Close the graphics device (saves fig4.jpeg).
# 关闭绘图设备（保存 fig4.jpeg）。


## 例: 多元正态生成(SVD法) / Example: Multivariate Normal via SVD
rmvn.svd = function(n, mu, Sigma)
# Function to generate MVN(mu, Sigma) using the Singular Value Decomposition (SVD).
# 用奇异值分解（SVD）生成 MVN(mu, Sigma) 的函数。
{
    # generate n random vectors from MVN(mu, Sigma) by SVD
    # 用 SVD 从 MVN(mu, Sigma) 生成 n 个随机向量
    d = length(mu)
    # Dimension.
    # 维数。
    S = svd(Sigma)
    # Compute the SVD of Sigma: Sigma = S$u %*% diag(S$d) %*% t(S$v).
    # 计算 Sigma 的 SVD：Sigma = S$u %*% diag(S$d) %*% t(S$v)。
    R = S$u %*% diag(sqrt(S$d)) %*% t(S$v)
    # R is another matrix square root of Sigma.
    # R 是 Sigma 的另一个矩阵平方根。
        
    Z = matrix(rnorm(n*d), nrow=n, ncol=d)
    # n x d matrix of standard normal values.
    # n 行 d 列的标准正态矩阵。
    X = Z %*% R + matrix(mu, n, d, byrow=TRUE)
    # Transform to get MVN(mu, Sigma).
    # 变换得到 MVN(mu, Sigma)。
    X
    # Return the sample.
    # 返回样本。
}

# generate the sample mean and covariance parameters
# 生成样本均值与协方差参数
n = 1000
# Sample size.
# 样本量。
mu = c(0, 0)
# Mean vector.
# 均值向量。
Sigma = matrix(c(1, 0.9, 0.9, 1), nrow = 2, ncol = 2)
# Covariance matrix.
# 协方差矩阵。
    
X = rmvn.svd(n, mu, Sigma)
# Generate using the SVD method.
# 用 SVD 法生成。
print(apply(X, 2, mean))
# Sample means.
# 样本均值。
print(cor(X))
# Sample correlations.
# 样本相关系数。
    
jpeg("fig5.jpeg", height=800, width=800, quality = 100)
# Open graphics device to save fig5.jpeg.
# 打开绘图设备保存 fig5.jpeg。
plot(X, xlab = "x", ylab = "y", pch = 20)
# Scatter plot.
# 散点图。
dev.off()
# Close the device (saves fig5.jpeg).
# 关闭设备（保存 fig5.jpeg）。

 
## 例: 多元正态生成(Choleski分解法) / Example: Multivariate Normal via Choleski
rmvn.Choleski = function(n, mu, Sigma)
# Function to generate MVN(mu, Sigma) using Choleski decomposition.
# 用 Choleski 分解生成 MVN(mu, Sigma) 的函数。
{
    # generate n random vectors from MVN(mu, Sigma) by Choleski
    # 用 Choleski 分解从 MVN(mu, Sigma) 生成 n 个随机向量
    d = length(mu)
    # Dimension.
    # 维数。
    Q = chol(Sigma)
    # Q is the upper-triangular Choleski factor, so t(Q) %*% Q = Sigma.
    # Q 是上三角 Choleski 因子，满足 t(Q) %*% Q = Sigma。
        
    Z = matrix(rnorm(n*d), nrow=n, ncol=d)
    # n x d standard normal matrix.
    # n 行 d 列标准正态矩阵。
    X = Z %*% Q + matrix(mu, n, d, byrow=TRUE)
    # Transform to get MVN(mu, Sigma).
    # 变换得到 MVN(mu, Sigma)。
    X
    # Return the sample.
    # 返回样本。
}
    
y = subset(x=iris, Species=="virginica")[, 1:4]
# Use the first 4 columns of the "virginica" species from the iris dataset.
# 取 iris 数据集中 "virginica" 品种的前 4 列。
mu = apply(y, 2, mean)
# Sample mean vector of the 4 variables.
# 4 个变量的样本均值向量。
Sigma = cov(y)
# Sample covariance matrix.
# 样本协方差矩阵。
mu
# Print the mean vector.
# 打印均值向量。
Sigma
# Print the covariance matrix.
# 打印协方差矩阵。

X = rmvn.Choleski(200, mu, Sigma)
# Generate 200 vectors from this fitted MVN using Choleski.
# 用 Choleski 法从这个拟合的 MVN 生成 200 个向量。
    
jpeg("fig6.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save fig6.jpeg.
# 打开绘图设备保存 fig6.jpeg。
pairs(X)
# Draw a scatterplot matrix of all pairs of the 4 variables.
# 画 4 个变量两两之间的散点图矩阵。
dev.off()
# Close the device (saves fig6.jpeg).
# 关闭设备（保存 fig6.jpeg）。
    

## 例: 多元正态生成 / Example: Multivariate Normal (comparing methods)
library(MASS)
# Load the MASS package (provides mvrnorm).
# 加载 MASS 包（提供 mvrnorm 函数）。
library(mvtnorm)
# Load the mvtnorm package (provides rmvnorm).
# 加载 mvtnorm 包（提供 rmvnorm 函数）。
n = 100          #sample size
# n = 样本量
d = 30           #dimension
# d = 30 维数
N = 2000         #iterations
# N = 2000 迭代次数
    
set.seed(10)
# Set a seed so results are reproducible.
# 设置种子，使结果可复现。
mu = numeric(d)
# mu = a vector of d zeros (the mean).
# mu = 一个长度为 d 的全零向量（均值）。
Sigma = cov(matrix(rnorm(n*d), n, d))
# Sigma = a random d x d covariance matrix generated from data.
# Sigma = 由数据生成的一个随机的 d x d 协方差矩阵。

set.seed(100)
system.time(for (i in 1:N) rmvn.eigen(n, mu, Sigma))
# Time how long the spectral-decomposition method takes over N iterations.
# 统计 N 次迭代中谱分解法所花的时间。
    
set.seed(100)
system.time(for (i in 1:N) rmvn.svd(n, mu, Sigma))
# Time the SVD method.
# 统计 SVD 法的时间。
    
set.seed(100)
system.time(for (i in 1:N) rmvn.Choleski(n, mu, Sigma))
# Time the Choleski method.
# 统计 Choleski 法的时间。
    
set.seed(100)
system.time(for (i in 1:N) mvrnorm(n, mu, Sigma))
## need package MASS / 需要 MASS 包
# Time the built-in mvrnorm from MASS.
# 统计 MASS 包自带 mvrnorm 的时间。
    
set.seed(100)
system.time(for (i in 1:N) rmvnorm(n, mu, Sigma, method="eigen"))
## need package mvtnorm / 需要 mvtnorm 包
# Time rmvnorm with the eigen method.
# 统计 rmvnorm 使用 eigen 方法的时间。
    
set.seed(100)
system.time(for (i in 1:N) rmvnorm(n, mu, Sigma, method="svd"))
## need package mvtnorm / 需要 mvtnorm 包
# Time rmvnorm with the svd method.
# 统计 rmvnorm 使用 svd 方法的时间。
    
set.seed(100)
system.time(for (i in 1:N) rmvnorm(n, mu, Sigma, method="chol"))
## need package mvtnorm / 需要 mvtnorm 包
# Time rmvnorm with the chol (Choleski) method.
# 统计 rmvnorm 使用 chol 方法的时间。
    
detach(package:MASS)
# Unload the MASS package from the search path.
# 从搜索路径中卸载 MASS 包。
detach(package:mvtnorm)
# Unload the mvtnorm package.
# 卸载 mvtnorm 包。
    

library(MASS)
# Reload MASS for the next examples.
# 重新加载 MASS 包用于下面的例子。
loc.mix.0 = function(n, p, mu1, mu2, Sigma)
# Generate samples from a bivariate normal "location mixture".
# 生成双变量正态"位置混合"的样本。
# Each observation comes from either mu1 or mu2 with probability p.
# 每个观测以概率 p 来自 mu1 或 mu2。
{
    #generate sample from BVN location mixture
    # 生成 BVN 位置混合样本
    X = matrix(0, n, length(mu1))
    # Pre-allocate an n x d matrix of zeros.
    # 预分配一个 n 行 d 列的全零矩阵。

    for (i in 1:n)
    # Loop over each observation.
    # 逐个观测循环。
    {
        k = rbinom(1, size = 1, prob = p)
        # Draw a Bernoulli(p) indicator: 1 means group 1, 0 means group 2.
        # 抽取一个 Bernoulli(p) 指示：1 表示第一组，0 表示第二组。
        if (k)
            {X[i,] = mvrnorm(1, mu = mu1, Sigma)}
            # If k=1, draw from MVN(mu1, Sigma).
            # 如果 k=1，从 MVN(mu1, Sigma) 抽取。
        else
            {X[i,] = mvrnorm(1, mu = mu2, Sigma)}
            # Otherwise draw from MVN(mu2, Sigma).
            # 否则从 MVN(mu2, Sigma) 抽取。
    }
    return(X)
    # Return the mixture sample.
    # 返回混合样本。
}

x = loc.mix.0(10000, 0.5, rep(0, 4), 2:5, Sigma = diag(4))
# Generate 10000 samples: half from N(0, I) and half from N((2,3,4,5), I).
# 生成 10000 个样本：一半来自 N(0, I)，一半来自 N((2,3,4,5), I)。
x
# Print the sample.
# 打印样本。

loc.mix = function(n, p, mu1, mu2, Sigma)
# Version 2 of the location mixture, vectorized (faster).
# 位置混合的版本 2，使用向量化写法（效率更高）。
{
    #generate sample from BVN location mixture, version 2
    # 生成 BVN 位置混合样本，版本 2
    n1 = rbinom(1, size = n, prob = p)
    # Draw group sizes: n1 comes from group 1.
    # 抽取第一组的数量：n1 来自第一组。
    n2 = n - n1
    # The rest (n2) come from group 2.
    # 其余 n2 来自第二组。
    x1 = mvrnorm(n1, mu = mu1, Sigma)
    # Draw all group-1 points at once.
    # 一次性生成所有第一组数据。
    x2 = mvrnorm(n2, mu = mu2, Sigma)
    # Draw all group-2 points at once.
    # 一次性生成所有第二组数据。
    X = rbind(x1, x2)            #combine the samples
    # X = rbind(x1, x2)：把两组按行合并成一个矩阵。
    return(X[sample(1:n), ])      #mix them
    # Sample rows randomly to mix the two groups' order.
    # 随机打乱行顺序，把两组混在一起。
}

x = loc.mix(10000, 0.5, rep(0, 4), 2:5, Sigma = diag(4))
# Generate 10000 samples using the vectorized version.
# 用向量化版本生成 10000 个样本。
x
# Print the sample.
# 打印样本。
    
    
jpeg("fig7.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save fig7.jpeg.
# 打开绘图设备保存 fig7.jpeg。
r = range(x) * 1.2
# Set the x-axis range a bit wider than the data range.
# 把横轴范围设得比数据范围稍宽。
par(mfrow = c(2, 2))
# Set the plotting layout to a 2 x 2 grid (4 subplots).
# 把绘图布局设为 2 行 2 列（4 个子图）。
for (i in 1:4)
# Loop over the 4 variables.
# 循环 4 个变量。
    hist(x[ , i], xlim = r, ylim = c(0, .3), freq = FALSE,
    main = "", breaks = seq(-5, 10, 0.5))
    # Draw a histogram (density) of each variable column.
    # 画每个变量列的直方图（密度）。
dev.off()
# Close the device (saves fig7.jpeg).
# 关闭设备（保存 fig7.jpeg）。

detach(package:MASS)
# Unload the MASS package.
# 卸载 MASS 包。



