## 例: AR法 / Example: Acceptance-Rejection Method
# The Acceptance-Rejection (AR) method draws a candidate sample and keeps it with
# some probability, so the accepted values follow the desired distribution.
# 接受-拒绝（AR）法：先抽取一个候选样本，再以一定概率决定是否接受，
# 这样被接受的值就服从我们想要的分布。
# Here we generate a Beta(2,2) distribution on (0,1), whose density is f(x)=6x(1-x).
# 这里生成 (0,1) 上的 Beta(2,2) 分布，其密度函数为 f(x)=6x(1-x)。

n = 1000
# Target sample size (how many accepted values we want).
# 目标样本量（我们想要多少个被接受的值）。
k = 0
# k = number of accepted values so far.
# k = 到目前为止已经接受的数量。
j = 0
# j = total number of candidate values drawn (used to measure acceptance rate).
# j = 总共抽取的候选值数量（用来衡量接受率）。
y = numeric(n)
# Create an empty numeric vector of length n to store the accepted values.
# 创建一个长度 n 的空向量，用来存放被接受的值。

while (k < n)
# Keep drawing until we have accepted n values.
# 一直抽样，直到接受了 n 个值为止。
{
    u = runif(1)
    # Draw one uniform random number u in [0,1).
    # 抽取一个 [0,1) 均匀随机数 u。
    j = j + 1
    # Increase the counter of total draws.
    # 总抽取次数加 1。
    x = runif(1)
    # Draw one candidate x in [0,1) from the proposal distribution.
    # 从建议分布中抽取一个候选值 x（这里建议分布是 [0,1) 均匀分布）。
    if (x * (1-x) > u)
    # Acceptance test. Here the target density f(x)=6x(1-x) is compared with u.
    # 接受判断。这里目标密度 f(x)=6x(1-x) 与 u 比较。
    # Since 6x(1-x) <= 1.5, we accept when x*(1-x) is large enough relative to u.
    # 因为 6x(1-x) <= 1.5，所以当 x*(1-x) 相对 u 足够大时就接受。
    {
        k = k + 1
        # One more value accepted.
        # 又接受了一个值。
        y[k] = x
        # Store the accepted candidate into y.
        # 把被接受的候选值存入 y。
    }
}

y
# Print the accepted sample (n values from Beta(2,2)).
# 打印被接受的样本（n 个 Beta(2,2) 分布的值）。
j
# Total number of candidates drawn; n/j is roughly the acceptance rate.
# 总共抽取的候选数；n/j 大致就是接受率。
# A smaller j means a higher acceptance rate (more efficient).
# j 越小说明接受率越高（算法越高效）。

#compare empirical and theoretical percentiles
# 对比经验分位数与理论分位数。
p = seq(.1, .9, .1)
# A sequence of probabilities from 0.1 to 0.9.
# 从 0.1 到 0.9 的一个概率序列。
Qhat = quantile(y, p)
# Empirical quantiles of the sample y.
# 样本 y 的经验分位数。
Q = qbeta(p, 2, 2)
# Theoretical quantiles of the Beta(2,2) distribution.
# Beta(2,2) 分布的理论分位数。
se = sqrt(p * (1-p) / (n * dbeta(Q, 2, 2)))
# Approximate standard error of the empirical quantiles.
# 经验分位数的近似标准误差。
round(rbind(Qhat, Q, se), 3)
# Combine empirical and theoretical quantiles plus SE, rounded to 3 decimals.
# 把经验分位数、理论分位数和标准误差合并，并保留 3 位小数。


