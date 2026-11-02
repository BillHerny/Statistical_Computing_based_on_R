## 例: 变换法 / Example: Transformation Method
# The transformation method generates a target distribution by applying a transformation
# to some uniform random numbers u and v.
# 变换法：通过对均匀随机数 u 和 v 施加某个变换，来得到目标分布的随机数。
# Here it is used to generate the Logarithmic(theta) distribution.
# 这里用来生成 Logarithmic(theta) 分布。

n = 1000
# Sample size.
# 样本量。
theta = 0.5
# Parameter of the logarithmic distribution.
# 对数分布的参数。
u = runif(n)
# n uniform random numbers in [0,1).
# n 个 [0,1) 均匀随机数。
v = runif(n)
# Another n uniform random numbers (used by the transformation formula).
# 另外 n 个 [0,1) 均匀随机数（用于变换公式）。
x = floor(1 + log(v) / log(1 - (1 - theta)^u))
# Apply the transformation formula to get Logarithmic(theta) random numbers.
# 用变换公式得到 Logarithmic(theta) 分布随机数。
# The formula uses both u and v to produce the sample.
# 该公式同时用到 u 和 v 来产生样本。

k = 1:max(x)
# k = the possible values (support) from 1 up to the largest observed value.
# k = 可能取到的值（支持集），从 1 到观测到的最大值。
p = -1 / log(1 - theta) * theta^k / k
# Theoretical probabilities p_k of the logarithmic distribution.
# 对数分布的理论概率 p_k。
se = sqrt(p*(1-p)/n)
# Standard error of the empirical frequencies.
# 经验频率的标准误差。
p.hat = tabulate(x)/n
# Empirical frequencies from the sample x (tabulate counts each value).
# 样本 x 的经验频率（tabulate 统计每个值出现的次数，再除以 n）。
print(round(rbind(p.hat, p, se), 3))
# Compare empirical vs theoretical probabilities (rounded to 3 decimals).
# 对比经验概率与理论概率（保留 3 位小数）。

# Logarithmic, version 2
# 对数分布，第二个版本（写成函数，更方便复用且带参数检查）。
rlogarithmic2 = function(n, theta)
# Define a function to generate Logarithmic(theta) samples, version 2.
# 定义生成 Logarithmic(theta) 样本的函数，版本 2。
{
  stopifnot(all(theta > 0 & theta < 1))
  # Check that the parameter theta is in (0,1); if not, stop with an error.
  # 检查参数 theta 是否在 (0,1) 之间；如果不是，就报错停止。
  th = rep(theta, length=n)
  # Repeat theta n times, so each element can be used element-wise in the formula.
  # 把 theta 重复 n 次，这样公式可以按元素逐个使用。
  u = runif(n)
  # n uniform random numbers.
  # n 个均匀随机数。
  v = runif(n)
  # n uniform random numbers.
  # n 个均匀随机数。
  x = floor(1 + log(v) / log(1 - (1 - th)^u))
  # Apply the same transformation formula (now element-wise over th).
  # 用同样的变换公式（现在按元素对 th 逐个计算）。
  return(x)
  # Return the generated sample.
  # 返回生成的样本。
}

rlogarithmic2(1000, 0.5)
# Generate 1000 Logarithmic(0.5) random numbers using version 2.
# 用版本 2 生成 1000 个 Logarithmic(0.5) 随机数。


## 例: 变换法 / Example: Transformation Method (chi-square)
n = 1000
# Sample size.
# 样本量。
nu = 2
# Degrees of freedom for the chi-square distribution.
# 卡方分布的自由度。
X = matrix(rnorm(n*nu), n, nu)^2
# Generate n rows of nu standard normal values, then square each element.
# 生成 n 行、每行 nu 个标准正态值，再把每个元素平方。
# Squared standard normals sum to a chi-square distribution.
# 若干个标准正态的平方和服从卡方分布。
#method 1
# 方法 1
y = rowSums(X)
# Sum each row -> each y_i is the sum of nu squared normals -> chi-square(nu).
# 对每一行求和 -> 每个 y_i 是 nu 个平方正态之和 -> 卡方(nu) 分布。
#method 2
# 方法 2
y = apply(X, 1, sum)
# apply(X, 1, sum) also sums each row (an alternative to rowSums).
# apply(X, 1, sum) 也是按行求和（rowSums 的另一种写法）。
y
# Print the chi-square sample.
# 打印卡方样本。
    

## 例: 混合法 / Example: Mixture Method
# A mixture distribution is a weighted average of several component distributions.
# 混合分布：若干个"分量分布"按权重加权平均得到的分布。
# Here we mix 5 gamma distributions with different rates.
# 这里把 5 个不同 rate 的 Gamma 分布混合起来。
n = 5000
# Sample size.
# 样本量。
k = sample(1:5, size=n, replace=TRUE, prob=(1:5)/15)
# Randomly choose a component index 1..5 for each observation.
# 为每个观测随机选择一个分量编号 1..5。
# prob=(1:5)/15 = proportional weights: 1/15, 2/15, 3/15, 4/15, 5/15.
# prob=(1:5)/15 = 比例权重：1/15、2/15、3/15、4/15、5/15。
rate = 1/k
# The rate for each component depends on the chosen index k.
# 每个分量的 rate 由所选分量编号 k 决定。
x = rgamma(n, shape=3, rate=rate)
# Draw from a Gamma(shape=3, rate) where the rate varies per observation.
# 从 Gamma(shape=3, rate) 抽取，其中 rate 因观测而异。
# This gives a mixture of gamma distributions.
# 这样就得到一个 Gamma 混合分布。

jpeg("fig2.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save the plot to fig2.jpeg.
# 打开绘图设备，把图保存到 fig2.jpeg。
plot(density(x), xlim=c(0,40), ylim=c(0,.3), lwd=3, xlab="x", main="")
# Plot the estimated density of the mixture sample x.
# 画混合样本 x 的估计密度曲线。
for (i in 1:5) lines(density(rgamma(n, 3, 1/i)))
# Overlay the 5 individual gamma densities for comparison.
# 叠加 5 个单独的 gamma 密度曲线作对比。
dev.off()
# Close the graphics device (saves fig2.jpeg).
# 关闭绘图设备（保存 fig2.jpeg）。


## 例: 混合法 / Example: Mixture Method (density function)
f = function(x, lambda, theta)
# Define the mixture density function.
# 定义混合密度函数。
# x = input values, lambda = component rates, theta = mixture weights.
# x = 输入值，lambda = 各分量 rate，theta = 混合权重。
{
  fx = sum(dgamma(x, 3, lambda) * theta)
  # Weighted average of the gamma densities at x.
  # 在 x 处各 gamma 密度的加权平均。
  return(fx)
  # Return the mixture density value.
  # 返回混合密度的值。
}

p = c(.1,.2,.2,.3,.2)
# Mixture weights for the 5 components (sum to 1).
# 5 个分量的混合权重（加起来为 1）。
lambda = c(1,1.5,2,2.5,3)
# The 5 component rates.
# 5 个分量的 rate。

x = seq(0, 8, length=200)
# Create a grid of x values from 0 to 8 (200 points) for plotting.
# 创建从 0 到 8 的 x 网格（200 个点）用于画图。
dim(x) = length(x)
# Make x a column vector (so apply works properly).
# 把 x 变成列向量（这样 apply 才能正确工作）。
y = apply(x, 1, f, lambda=lambda, theta=p)
# Evaluate the mixture density f at every grid point.
# 在每个网格点计算混合密度 f 的值。

jpeg("fig3.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save the plot to fig3.jpeg.
# 打开绘图设备把图保存到 fig3.jpeg。
plot(x, y, type="l", ylim=c(0,.85), lwd=3, ylab="Density")
# Plot the mixture density curve as a line.
# 用线图画出混合密度曲线。
for (j in 1:5)
# Loop over the 5 components.
# 循环 5 个分量。
{
  y = apply(x, 1, dgamma, shape=3, rate=lambda[j])
  # Compute the j-th component density at each grid point.
  # 在每个网格点计算第 j 个分量的密度。
  lines(x, y)
  # Overlay the component density curve.
  # 叠加这个分量的密度曲线。
}
dev.off()
# Close the graphics device (saves fig3.jpeg).
# 关闭绘图设备（保存 fig3.jpeg）。
    
    