## 例: 逆变换法 / Example: Inverse Transform Method
# The inverse transform method is a general way to generate random numbers from any distribution.
# 逆变换法是一种通用的随机数生成方法，可以从任意分布生成随机数。
# Idea: use a Uniform(0,1) random number u, then apply the inverse of the CDF F
# 思路：先产生一个 [0,1) 均匀随机数 u，再把分布函数 F 的反函数作用到 u 上。

n = 1000
# n = sample size (how many random numbers to generate).
# n = 样本量（要生成多少个随机数）。

u = runif(n)
# u = n uniform random numbers in [0, 1).
# u = n 个 [0, 1) 之间的均匀随机数。

x = u^(1/3)
# This generates random numbers from the distribution with density f(x)=3x^2 on (0,1).
# 这里通过逆变换法生成密度为 f(x)=3x^2（在 0 到 1 之间）的随机数。
# Its CDF is F(x)=x^3; solving F(x)=u gives x = u^(1/3).
# 它的分布函数是 F(x)=x^3，令 F(x)=u 反解得 x = u^(1/3)。

x
# Print the generated random numbers.
# 打印生成的随机数。


jpeg("fig1.jpeg", height=800, width=800, quality = 100)
# Open a graphics device to save the plot to the file fig1.jpeg.
# 打开一个绘图设备，把图保存到文件 fig1.jpeg。
# height/width = 图片像素大小, quality = 压缩质量.
# height/width = 图片像素大小，quality = 压缩质量。

hist(x, prob = TRUE, main = expression(f(x)==3*x^2))
# Draw a histogram of x. prob=TRUE means the y-axis shows density, not counts.
# 画 x 的直方图。prob=TRUE 表示纵轴是"密度"而不是"频数"。
# main=... sets the plot title using a mathematical expression.
# main=... 用数学表达式设置图的标题。

x = seq(0, 1, 0.01)
# Reassign x to a sequence from 0 to 1 with step 0.01 (used as grid for the curve).
# 把 x 重新赋值为从 0 到 1、步长 0.01 的序列（用作画曲线的横坐标网格）。

lines(x, 3*x^2)
# Draw the theoretical density curve f(x)=3x^2 on top of the histogram.
# 在直方图上叠加理论密度曲线 f(x)=3x^2。

dev.off()
# Close the graphics device (this saves the plot to the file).
# 关闭绘图设备（这一步才会把图片保存到文件）。


## 例: 逆变换法 / Example: Inverse Transform Method (exponential)
myrexp = function(n, lambda)
# Define a user-written function myrexp(n, lambda) that generates exponential random numbers.
# 定义一个自定义函数 myrexp(n, lambda)，用来产生指数分布随机数。
# n = sample size, lambda = the rate parameter.
# n = 样本量，lambda = 指数分布的率参数。
{
    u = runif(n)
    # u = n uniform random numbers in [0, 1).
    # u = n 个 [0, 1) 均匀随机数。
    
    x = -log(u)/lambda
    # Inverse transform for the exponential distribution.
    # 指数分布的逆变换公式。
    # The exponential CDF is F(x)=1-exp(-lambda*x); its inverse is x = -log(1-u)/lambda.
    # 指数分布 F(x)=1-exp(-lambda*x)，反函数是 x=-log(1-u)/lambda。
    # Since 1-u is also uniform in [0,1), it is written simply as -log(u)/lambda.
    # 因为 1-u 同样服从 [0,1) 均匀分布，所以直接写成 -log(u)/lambda。
}

x = myrexp(1000, lambda=1)
# Create 1000 exponential random numbers with rate lambda=1.
# 用 lambda=1 生成 1000 个指数分布随机数。
x
# Print the result.
# 打印结果。


## 例: 逆变换法 / Example: Inverse Transform Method (Bernoulli)
n = 1000
# Sample size.
# 样本量。
p = 0.4
# Success probability.
# 成功概率。
u = runif(n)
# n uniform random numbers in [0, 1).
# n 个 [0,1) 均匀随机数。
x = as.integer(u > 1-p)
# Generate a Bernoulli(p) sample (values 0 or 1) by inverse transform.
# 用逆变换法生成 Bernoulli(p) 样本（值为 0 或 1）。
# If u > 1-p then x=1 (success), otherwise x=0 (failure).
# 如果 u > 1-p，则 x=1（成功），否则 x=0（失败）。

mean(x)
# Sample mean: should be close to p=0.4.
# 样本均值：应该接近 p=0.4。
var(x)
# Sample variance: should be close to p*(1-p).
# 样本方差：应该接近 p*(1-p)。


## 例: 逆变换法 / Example: Inverse Transform Method (geometric)
n = 1000
# Sample size.
# 样本量。
p = 0.4
# Success probability of the geometric distribution.
# 几何分布的成功概率。
u = runif(n)
# n uniform random numbers in [0, 1).
# n 个 [0,1) 均匀随机数。
    
# Method 1
k = ceiling(log(1-u) / log(1-p))
# Generate a Geometric(p) sample via inverse transform, version 1.
# 用逆变换法生成几何分布样本，方法 1。
# Using the formula based on log(1-u).
# 基于 log(1-u) 的公式。
k
# Print the geometric random numbers.
# 打印几何分布随机数。

# Method 2
k = floor(log(u) / log(1-p))+1
# Generate a Geometric(p) sample, version 2 (an equivalent formula).
# 生成几何分布样本，方法 2（等价公式）。
# Using the formula based on log(u).
# 基于 log(u) 的公式。
k
# Print the geometric random numbers.
# 打印几何分布随机数。


## 例: 逆变换法 / Example: Inverse Transform Method (logarithmic)
#returns a random logarithmic(theta) sample size n
# 返回一个大小为 n 的 Logarithmic(theta) 分布随机样本。
rlogarithmic = function(n, theta)
# Define a function to generate a Logarithmic(theta) distribution sample.
# 定义生成 Logarithmic(theta) 分布样本的函数。
# n = sample size, theta = distribution parameter (0<theta<1).
# n = 样本量，theta = 分布参数（0<theta<1）。
{
    u = runif(n)
    # n uniform random numbers in [0, 1).
    # n 个 [0,1) 均匀随机数。
        
    N = ceiling(-16 / log10(theta))
    # Set an initial upper bound for the number of categories.
    # 设置类别数量的一个初始上界。
    k = 1:N
    # Index vector 1,2,...,N.
    # 索引向量 1,2,...,N。
    a = -1/log(1-theta)
    # Normalizing constant of the logarithmic distribution.
    # 对数分布的归一化常数。
    fk = exp(log(a) + k * log(theta) - log(k))
    # Probabilities p_k = a * theta^k / k for k=1,2,...
    # 各 k 的概率 p_k = a * theta^k / k。
    Fk = cumsum(fk)
    # Cumulative probabilities (the CDF values).
    # 累积概率（即分布函数 F 的值）。
        
    x = integer(n)
    # Create an integer vector of length n to hold the results.
    # 创建一个长度为 n 的整数向量用来存放结果。
    for (i in 1:n)
    # Loop over each of the n samples.
    # 对 n 个样本逐个循环。
    {
        x[i] = as.integer(sum(u[i] > Fk))
        # Inverse transform: find the first k where Fk reaches u[i].
        # 逆变换：找到第一个使得累积概率达到 u[i] 的 k。
            
        while (x[i] == N)
        # If u[i] is beyond the current upper bound N, extend the table.
        # 如果 u[i] 超过了当前上界 N，就扩展概率表。
        {
            logf = log(a) + (N+1)*log(theta) - log(N+1)
            # Compute the next probability (in log form) for k=N+1.
            # 计算 k=N+1 的下一个概率（用对数形式避免溢出）。
            fk = c(fk, exp(logf))
            # Append the new probability.
            # 追加新的概率。
            Fk = c(Fk, Fk[N] + fk[N+1])
            # Append the new cumulative probability.
            # 追加新的累积概率。
            N = N + 1
            # Increase the upper bound N.
            # 增大上界 N。
            x[i] = as.integer(sum(u[i] > Fk))
            # Recomputed the sampled value with the extended table.
            # 用扩展后的表重新计算取值。
        }
    }
    x + 1
    # Return the final sample (add 1 so values start at 1).
    # 返回最终样本（加 1 使取值从 1 开始）。
}

n = 1000
# Sample size.
# 样本量。
theta = 0.5
# Parameter of the logarithmic distribution.
# 对数分布的参数。
x = rlogarithmic(n, theta)
# Generate 1000 Logarithmic(0.5) random numbers.
# 生成 1000 个 Logarithmic(0.5) 随机数。
x
# Print the sample.
# 打印样本。
    
k = sort(unique(x))
# Unique values of the sample, sorted (used as the support of the distribution).
# 样本中出现的不同取值，并排序（用作分布的支持集）。
p = -1 / log(1 - theta) * theta^k / k
# Theoretical probabilities p_k.
# 理论概率 p_k。
se = sqrt(p*(1-p)/n)
# Standard error of the empirical frequencies.
# 经验频率的标准误差。
round(rbind(table(x)/n, p, se),3)
# Compare empirical frequencies vs theoretical probabilities (rounded to 3 decimals).
# 用 table(x)/n 得到经验频率，与理论概率 p 对比，最后保留 3 位小数。
    
    