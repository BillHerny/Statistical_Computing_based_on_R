setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch6/")


## NoteBook_20261214_Page29

## ===========================================================================
## 例3: 独立抽样 (Independence sampler) 方法 —— 两正态混合模型参数 p 的后验抽样
##  ---------------------------------------------------------------------------
##  模型: x_1,...,x_n 独立同分布, 来自两分量正态混合:
##        x_i 以概率 p     ~ N(mu_1, sigma_1^2)   (分量1)
##        x_i 以概率 1-p   ~ N(mu_2, sigma_2^2)   (分量2)
##  即混合密度  p*phi(x; mu_1, sigma_1) + (1-p)*phi(x; mu_2, sigma_2).
##  数据: 用生成参数 p = 0.2, mu = (0, 5), sigma = (1, 1), n = 50 造一批观测 x.
##  问题: 把 p 看作未知参数, 求它的后验分布 pi(p | x) ∝ 先验(p) * 似然 L(p),
##    这里似然  L(p) = prod_i [ p*phi(x_i; mu_1, sigma_1)
##                              + (1-p)*phi(x_i; mu_2, sigma_2) ],
##    目标后验取均匀先验 Beta(1,1) 下的后验: pi(p) ∝ L(p), p ∈ (0,1).
##  独立抽样法: 提议分布 g(p) 与链的当前位置 x_t 无关, 每次独立地抽 y ~ g,
##    接受率  r = [pi(y)/pi(x_t)] * [g(x_t)/g(y)]
##              = [L(y)/L(x_t)] * [g(x_t)/g(y)].
##    这里取 g = Beta(a, b), a=b=1 即 U(0,1) 均匀分布.
## ===========================================================================

## ---- 数据生成 ----
# setups
set.seed(999)           # 固定随机种子, 结果可复现
p=0.2                   # 真实的混合权重 (分量1 的占比)
n=50                    # 样本量
mu=c(0, 5)              # 两个正态分量的均值
sigma=c(1, 1)           # 两个正态分量的标准差

# generate the observed sample
i=sample(1:2, size=n, replace=TRUE, prob=c(p, 1-p))   # 每个观测的隐分量标签: 取 1 的概率 p, 取 2 的概率 1-p
x=rnorm(n, mu[i], sigma[i])                           # 按分量标签 i 从对应的正态分布抽观测值 x

## 观测样本的直方图 + 真实混合密度曲线 (检查数据是否符合模型设定)
# hist of sample x and true density
jpeg("fig11.jpeg", height=800, width=800, quality = 100)
hist(x, ylim=c(0, 0.4), freq=F)                       # 密度刻度直方图
z=seq(min(x), max(x), length=100)                     # 画密度曲线用的横坐标网格
lines(z, p*dnorm(z,mean=mu[1],sd=sigma[1])+(1-p)*dnorm(z,mean=mu[2],sd=sigma[2]))
dev.off()

## ---- 独立抽样法生成 Markov 链 (对 p 的后验分布抽样) ----
# generate markov chain
m=10000                 # 链长
xt=rep(0, m)            # xt[i] 存第 i 步的链状态 (即 p 的一个实现值)
a=1                     # 提议分布 Beta(a, b) 的参数 a
b=1                     # 提议分布 Beta(a, b) 的参数 b (a=b=1 即 U(0,1))
xt[1]=rbeta(1, a, b)    # 初值 x_1 ~ Beta(1,1)
y=rbeta(m, a, b)        # 预先独立地从提议分布 Beta(1,1) 抽 m 个候选值
u=runif(m)              # 预先抽好接受判定用的 m 个 U(0,1)
for (i in 2:m) 
{
  ## 候选值 p = y[i] 处的混合密度 (对每个观测 x_k 都算一遍, 得到长度 n 的向量):
  ##   fy[k] = y[i]*phi(x_k; mu_1, sigma_1) + (1-y[i])*phi(x_k; mu_2, sigma_2)
  fy=y[i]*dnorm(x, mu[1], sigma[1])+(1-y[i])*dnorm(x, mu[2], sigma[2])
  ## 同式计算当前状态 p = xt[i-1] 处的混合密度 (长度 n 的向量)
  fx=xt[i-1]*dnorm(x, mu[1], sigma[1])+(1-xt[i-1])*dnorm(x, mu[2], sigma[2])
  ## 接受率 r = [L(y)/L(x_t)] * [g(x_t)/g(y)]
  ##   prod(fy/fx) = L(y)/L(x_t): n 个观测的似然比连乘 (所以用 prod)
  ##   (xt^(a-1)*(1-xt)^(b-1)) / (y^(a-1)*(1-y)^(b-1)) = g(x_t)/g(y):
  ##        提议密度 Beta(a,b) 在 x_t 与 y 处的比值 (a=b=1 时恒为 1, 写出为了一般性)
  r=prod(fy/fx)*(xt[i-1]^(a-1)*(1-xt[i-1])^(b-1))/(y[i]^(a-1)*(1-y[i])^(b-1))
  
  if (u[i]<=r)          # u <= r 则接受候选值 y[i]
  {xt[i]=y[i]} 
  else                  # 否则拒绝, 链原地不动
  {xt[i]=xt[i-1]}
}

## 丢掉前 20% 的预热期, 用后 80% 的样本估计 p:
## p 的后验均值 (平方损失下的 Bayes 估计) = 去掉预热期后链的样本均值
index=(0.2*m+1):m 
p.est=mean(xt[index])
print(p.est)            # 与真值 p = 0.2 比较

## 后验分布的直方图 (横轴标为 p; prob=TRUE 即纵轴为密度)
# hist plot
jpeg("fig12.jpeg", height=800, width=1600, quality = 100)
hist(xt[(0.2*m+1):m], main="", xlab="p", prob=TRUE)
dev.off()
