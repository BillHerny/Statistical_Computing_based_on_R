###############################################################################
##  Bootstrap 自助法 / 重抽样方法
##  ---------------------------------------------------------------------------
##  核心思想:
##    把观测样本 x = (x_1, ..., x_n) 的经验分布 F_n 当作总体分布,
##    从 F_n 中有放回地抽 n 个观测, 得到 bootstrap 样本 x* = (x*_1,...,x*_n),
##    在 x* 上重算统计量得到 theta_hat^*(1);
##    独立重复 B 次, 得到 theta_hat^*(1), ..., theta_hat^*(B).
##    用这 B 个值的经验分布去近似 theta_hat 的抽样分布,
##    从而估计 theta 的标准差、偏差、置信区间等.
##
##  为什么"有放回": 有放回抽样才使 x*_i 与原始样本同分布, 且 x* 的样本量仍为 n.
##  理论上: 若 x_1,...,x_n iid ~ F, 则给定 x 时 x*_1,...,x*_n iid ~ F_n,
##          X* 与 X 的关系  ≈  X 与 F 的关系 (plug-in 原理).
##
##  本脚本小节:
##    (0) 一次重抽样的手工演示
##    (1) 经验分布 F_n 与 F_n^* 的对比
##    (2) law 数据相关系数 tau 的标准误 (Bootstrap estimate of SE)
##    (3) 两种现成实现: boot::boot 与 bootstrap::bootstrap
##    (4) 正态方差 sigma^2 的偏差估计 (Bootstrap estimate of bias)
##    (5) law 数据 tau 的偏差与标准误
##    (6) patch 数据 theta = mean(y)/mean(z) 的偏差与标准误
###############################################################################

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch4/")
## ===========================================================================
## (0) 一次 bootstrap 重抽样: 看清"有放回抽 n 个"到底在做什么
## ===========================================================================
set.seed(999)                       # 固定随机种子, 保证结果可重复
orig.sample = rexp(20, rate=1)      # 原始样本: Exp(1), n = 20 (均值 1)
orig.sample                         # 打印原始样本
n = length(orig.sample)             # n = 20

## 方法一: 先抽"下标"再取值 (推荐, 因为下标还能用于回归/多变量情形)
boot.ind = sample(1:n, size=n, replace=T)
##  sample(1:n, size=n, replace=T): 从 1..n 中有放回抽 n 个下标,
##  因为是放回, 所以必然有重复下标, 也必然有下标没被抽到.
boot.ind                            # 打印被抽中的下标(含重复)

boot.sample = orig.sample[boot.ind] # 用下标取出 bootstrap 样本
boot.sample                         # 与原始样本的差别: 有些值重复, 有些值缺失

## 方法二: 直接对数据抽样(等价写法)
## boot.sample2 = sample(orig.sample, size=n, replace=TRUE)


## ===========================================================================
## (1) 经验分布 F_n 与 bootstrap 经验分布 F_n^*
##     对离散数据, F_n(j) = (1/n) * #{i : x_i <= j},
##     F_n^*(j) = P_*(X^* <= j) = (1/n) * #{i : x^*_i <= j}.
##     bootstrap 的"合理性"就在于 F_n^* ≈ F_n (B 越大越接近).
## ===========================================================================
## 辅助函数 freq(m, x): 把取值 1..m 的频数整理成"标准"向量
##  - table(x) 给出"非零频数 + 名字(取值)", 直接取 table 会丢掉频数为 0 的取值
##  - rep(0, m) 先把 1..m 全部置 0, 再把非零频数填进去, 缺失的保持 0
##  - b[as.integer(names(a))] = a: 用"取值"当下标赋值
## 注意: 该函数要求 x 的取值是 1,2,...,m 这样的正整数 (下标从 1 开始!)
freq=function(m, x)
{
  a=table(x)                     # 频数表: names 是取值, 值是频数
  b=rep(0, m)                    # 长度为 m 的全 0 向量
  b[as.integer(names(a))]=a      # 按取值把频数填到对应位置
  return(b)
}

## 构造一个小样本, 取值 1..5 (假定它是 Poisson(2) 的一次抽样)
x=c(2,2,1,1,5,4,4,3,1,2)
n=length(x)                      # n = 10
m=max(x)                         # 最大取值 5, 故只需考虑 1..5

## 原始样本的经验分布 F_n
orig.prob=table(x)/n             # 频率 P(X = j), j = 1..5
orig.ecdf=cumsum(orig.prob)      # 累积频率 F_n(j)

## Bootstrap: 反复重抽样 B 次, 每次记录一份"相对频数"
B=200
rf=matrix(0, nrow=B, ncol=m)     # 第 b 行 = 第 b 次重抽样得到的 (p_1,...,p_m)
for(b in 1:B)
{
  xb=sample(x, n, replace=T)     # 从原始样本中有放回抽 n 个
  rf[b,]=freq(m, xb)/n           # 该次重抽样的相对频数
}
## 对每个取值 j, 把 B 次的相对频数取平均 => E_*(p^*_j), 即 bootstrap 版本的 F_n^*
boot.prob=apply(rf, 2, mean)     # apply(..., 2, mean): 沿列(每个取值)求均值
boot.ecdf=cumsum(boot.prob)      # bootstrap 的累积分布

## 真值(假如 x 真的是 Poisson(2) 的样本)
true.prob=dpois(1:5, lambda=2)   # 真实概率质量函数
true.cdf =ppois(1:5, lambda=2)   # 真实累积分布函数

## 三者对比: 原始样本 / bootstrap / 真值
prob.result=rbind(orig.prob, boot.prob, true.prob)
rownames(prob.result)=c("Orig", "Bootstrap", "True")
print(prob.result)

cdf.result=rbind(orig.ecdf, boot.ecdf, true.cdf)
rownames(cdf.result)=c("Orig", "Bootstrap", "True")
print(cdf.result)

## 观察要点:
##  1) Bootstrap 那一行与 Orig 几乎一样, 说明 F_n^* 是 F_n 的"无偏"近似
##     (严格说 E_*(p^*_j) = p_j, 因为重抽样的期望频率等于原样本频率);
##  2) 但二者都偏离 True —— 这是抽样误差(n=10 太小), bootstrap 无法修复,
##     它只能模拟"以 F_n 为总体"时的波动.


## ===========================================================================
## (2) 相关系数 tau 的标准误: Bootstrap estimate of SE
##     se_B = sd(theta_hat^*(1), ..., theta_hat^*(B))
##     用 law 数据(15 所法学院的 LSAT 与 GPA)
## ===========================================================================
library(bootstrap)               # 该包提供 law / patch 数据集以及 bootstrap() 函数
law                              # 查看数据: 2 列 (LSAT, GPA), 15 行
tau=cor(law$LSAT, law$GPA)       # 样本相关系数, 即 tau 的 plug-in 估计
print(tau)

B=200                            # 重抽样次数(演示用 200 就够; 正式计算常取 2000)
n=nrow(law)                      # n = 15
tau.boot=rep(0, B)               # 存放 B 个 bootstrap 重复
for (b in 1:B)
{
  i=sample(1:n, size=n, replace=TRUE)   # 有放回抽 15 个下标
  LSAT=law$LSAT[i]                      # LSAT 与 GPA 必须用同一组下标,
  GPA=law$GPA[i]                        # 才能保持"配对"结构(否则相关系数无意义)
  tau.boot[b]=cor(LSAT, GPA)            # 第 b 个 bootstrap 重复
}
tau.se=sd(tau.boot)              # bootstrap 标准误
print(tau.se)
## 注: B 只有 200 时 se 本身也有随机误差, 大致正比于 1/sqrt(2B) ≈ 5%;
##     所以重抽样次数建议取 B >= 1000.

## 把 bootstrap 分布画出来(prob=TRUE 表示画密度而不是频数)
jpeg("fig1.jpeg", height=800, width=800, quality = 100)
hist(tau.boot, prob = TRUE)
dev.off()


## ===========================================================================
## (3) 两种现成实现
##     boot 包:        boot(data, statistic, R)
##                     statistic(data, i) —— 第 2 个参数是"下标向量"
##     bootstrap 包:   bootstrap(1:n, B, theta, x)
##                     theta(i, x)       —— 第 1 个参数是下标, 顺序相反!
##     两个包参数顺序不同, 是常见的出错点.
## ===========================================================================
## ---- 3a) boot::boot ----
library(bootstrap)
law

tau=function(x, i)               # x 是原数据, i 是重抽样下标
{
  xi=x[i,]                       # 按 i 取出行(有放回, 故有重复行)
  cor(xi[,1], xi[,2])            # 第 1 列与第 2 列的相关系数
}

library(boot)                    # 注意: boot 包与 bootstrap 包不要同时 attach,
                                 # 两者都有同名/近名函数, 容易混淆
obj=boot(data=law, statistic=tau, R=2000)   # R 就是重抽样次数 B
print(obj)                       # 输出里 "Bootstrap Statistics" 的 t1* 即 tau^*

tau.se=sd(obj$t)                 # obj$t 是长度 R 的 bootstrap 重复向量
print(tau.se)
detach(package:boot)


## ---- 3b) bootstrap::bootstrap ----
library(bootstrap)
law
n=nrow(law)

tau=cor(law$LSAT, law$GPA)
print(tau)

theta=function(i, x)             # 注意参数顺序: 先下标, 后数据
{
  cor(x[i,1], x[i,2])
}

obj=bootstrap(1:n, 2000, theta, law)   # (原下标集合, B, 统计量, 数据)
print(obj)
tau.se=sd(obj$thetastar)         # 结果存在 thetastar 里
print(tau.se)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               
detach(package:bootstrap)

##20261109page19
## ===========================================================================
## (4) Bootstrap estimate of bias
##     bias_B = E_*(theta_hat^*) - theta_hat
##            ≈ mean(theta_hat^*(1..B)) - theta_hat
##
##     例子: 正态总体方差 sigma^2 的 MLE 是 sigma2.hat = (n-1)/n * S^2,
##     已知 E[sigma2.hat] = (n-1)/n * sigma^2, 所以理论偏差 = -sigma^2/n.
##     用 n = 10, sigma = 2 验证: 理论偏差 = -4/10 = -0.4.
## ===========================================================================
n=10
mu=0
sigma=2

## 说明: 这里没有 set.seed(), 所以每次运行 x 不同, 结果会略有波动;
##       若想复现, 可在此处加 set.seed(123).
x=rnorm(n, mean=mu, sd=sigma)    # 生成样本
sigma2.hat=(n-1)*var(x)/n        # 方差的 MLE (除以 n 而不是 n-1)

B=2000
sigma2.b=rep(0, B)
for (b in 1:B)
{
  i=sample(1:n, size=n, replace=TRUE)
  sigma2.b[b]=(n-1)*var(x[i])/n  # 在 bootstrap 样本上重算同一个估计量
}
sigma2.bias=mean(sigma2.b)-sigma2.hat   # bootstrap 偏差估计
print(c(sigma2.hat, sigma2.bias))       # 第 2 个数应接近 -0.4

#20261109page22
## ===========================================================================
## (5) law 数据 tau 的偏差与标准误(同时给出两个量)
## ===========================================================================
set.seed(999)
library(bootstrap)
law
n=nrow(law)
theta.hat=cor(law$LSAT, law$GPA) # 点估计

B=2000
theta.b=rep(0, B)
for (b in 1:B)
{
  i=sample(1:n, size=n, replace=TRUE)
  LSAT=law$LSAT[i]
  GPA=law$GPA[i]
  theta.b[b]=cor(LSAT, GPA)
}
theta.bias=mean(theta.b)-theta.hat   # 偏差
theta.se=sd(theta.b)                 # 标准误
print(c(theta.hat, theta.bias, theta.se))
detach(package:bootstrap)
## 结论: tau 的偏差很小(约 -0.003), 标准误约 0.13; 与第 4 章习题 1 的
##       Jackknife 结果(偏差 -0.0065, 标准误 0.1425)可以互相印证.


## ---- 5b) 同样的计算, 用 boot 包一行搞定 ----
set.seed(999)
library(bootstrap)
law

tau=function(x, i)
{
  xi=x[i,]
  cor(xi[,1], xi[,2])
}

library(boot)
obj=boot(data=law, statistic=tau, R=2000)
print(obj)                       # bias 与 std.error 已包含在输出中
detach(package:boot)
detach(package:bootstrap)

#20261109page27
## ===========================================================================
## (6) patch 数据: theta = mean(y)/mean(z) 的偏差与标准误
##     patch 是"贴片药剂"数据(y = 血药浓度增量, z = 贴片面积等),
##     theta 是非线性统计量(两个样本均值之比), 没有简单的解析方差,
##     正是 bootstrap 的典型用武之地.
## ===========================================================================
data(patch, package="bootstrap")
patch                            # 8 行 2 列
n=nrow(patch)                    # n = 8 (样本非常小!)
theta.hat=mean(patch$y)/mean(patch$z)

B=2000
theta.b=rep(0, B)
for (b in 1:B)
{
  i=sample(1:n, size=n, replace=TRUE)
  y=patch$y[i]                   # y 与 z 必须用同一组下标(配对)
  z=patch$z[i]
  theta.b[b]=mean(y)/mean(z)
}
theta.bias=mean(theta.b)-theta.hat
theta.se=sd(theta.b)
print(list(Est=theta.hat, Bias=theta.bias, SE=theta.se))
## 该 theta 同时出现在第 3 节 Jackknife、第 4 节 JAB、第 5 节置信区间中,
## 可以把几种方法算出的 bias / se 放在一起比较.
