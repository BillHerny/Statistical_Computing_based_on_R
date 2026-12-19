###############################################################################
## 第3章 假设检验（Hypothesis Testing）—— 用模拟评价检验的好坏
##
## 【两个关键概念】
##   第一类错误率（Type I error，α）：原假设 H0 本来是对的，却被拒绝了。
##       理想情况下它应该等于我们设定的 α（通常 0.05）。
##   功效（Power，1-β）：原假设 H0 是错的，我们正确地拒绝了它。
##       功效越高，说明检验越能发现真实存在的差异。
##
## 【本文件做什么？】
##   用计算机重复模拟很多次实验，统计"拒绝 H0 的比例"，
##   从而验证：当 H0 成立时拒绝率是否接近 α；当 H0 不成立时功效有多大。
##   还会比较 KS、Lilliefors、Shapiro-Wilk、Anderson-Darling、Energy
##   五种正态性检验在"数据混有异常值"时的功效。
##
## 【读代码前记住】
##   m     = 重复模拟多少次实验
##   n     = 每次实验的样本量
##   alpha = 显著性水平
##   prob  = 每次实验是否拒绝 H0（1 = 拒绝，0 = 不拒绝）
##   mean(prob) 就是"拒绝 H0 的比例"
###############################################################################

## ============================================================================
## 第一部分：第一类错误率（H0 为真时，错误拒绝 H0 的比例）
## ----------------------------------------------------------------------------
## 例 1：正态总体，σ 已知，双侧检验 H0: μ = 0
##   检验统计量：Z = √n(\bar{X} - μ0)/σ
##   当 |Z| >= z_{1-α/2}（约 1.96）时拒绝 H0。
## ============================================================================
## 假设检验
## Empirical Type I error rate  
## normal distribution with known sigma

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch3/")
set.seed(999)                          # 固定随机种子，结果可重复
m=1000                                 # 重复实验次数
n=50                                   # 每次实验的样本量
alpha=0.05                             # 显著性水平
mu0=0                                  # 原假设中的均值（真值也是 0，所以 H0 成立）
sigma=1                                # 已知的总体标准差

## qnorm(0.975) ≈ 1.96，双侧检验的临界值。
uq=qnorm(1-alpha/2)

prob=rep(0, m)
for (j in 1:m)
{
  ## 生成一组样本。因为真值就是 mu0，所以 H0 成立。
  x=rnorm(n, mean=mu0, sd=sigma)
  
  ## 计算检验统计量 Z。
  tobs=sqrt(n)*(mean(x)-mu0)/sigma
  
  ## |Z| 超过临界值就拒绝 H0，记为 TRUE（1）。
  prob[j]=(abs(tobs)>=uq)
}

## 拒绝比例就是第一类错误率，应该接近 alpha = 0.05。
error1=mean(prob)                   

## 这个比例本身的标准误。
error1.se=sqrt(error1*(1-error1)/m) 

c(error1, error1.se)


## ============================================================================
## 例 2：正态总体，σ 未知，双侧 t 检验 H0: μ = 0
##   检验统计量：t = √n(\bar{X} - μ0)/s，与 t 分布临界值比较。
## ============================================================================
## normal distribution with unknown sigma
set.seed(999)
m=1000                                 
n=50                                  
alpha=0.05
mu0=0                                  
sigma=1                                

## t 分布的临界值，自由度 df = n-1。
tq=qt(1-alpha/2, df=n-1)

prob=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n, mean=mu0, sd=sigma)
  
  ## 注意分母换成了样本标准差 sd(x)，不再是已知的 σ。
  tobs=sqrt(n)*(mean(x)-mu0)/sd(x)
  prob[j]=(abs(tobs)>=tq)
}

## 同样，拒绝比例应该接近 alpha。
error1=mean(prob)                   
error1.se=sqrt(error1*(1-error1)/m) 
c(error1, error1.se)


## ============================================================================
## 例 3：用 R 自带的 t.test 函数做单侧检验 H0: μ = 500，H1: μ > 500
## ----------------------------------------------------------------------------
## t.test(..., alternative="greater", mu=mu0) 会直接给出 p 值：
##   p 值 < alpha 时拒绝 H0。
## 因为数据真的是从 μ = 500 生成的，所以 H0 成立，
## 理论上有约 alpha = 5% 的概率会错误拒绝。
## ============================================================================
## normal distribution with unknown sigma
set.seed(999)
m=1000
n=20
alpha=0.05
mu0=500
sigma=100
       
## pv 存放每次检验的 p 值。
pv=rep(0, m)    
for (j in 1:m) 
{
  x=rnorm(n, mean=mu0, sd=sigma)
  
  ## 单侧（greater）t 检验，原假设均值等于 mu0。
  ttest=t.test(x, alternative="greater", mu=mu0)
  
  ## $p.value 取出检验结果中的 p 值。
  pv[j]=ttest$p.value
}

## p 值小于 alpha 的比例 = 拒绝 H0 的比例。
error1=mean(pv<alpha)
error1.se=sqrt(error1*(1-error1)/m)
c(error1, error1.se)

## 画图：拒绝率随重复次数的变化，应该逐渐稳定在 0.05 附近。
## 上述程序设置m=100000画图
jpeg("fig2.jpeg", height=800, width=1200, quality = 100)
plot(1:m, cumsum(pv<alpha)/1:m, type="l")
abline(h=0.05)
dev.off()


## ============================================================================
## 例 4：泊松分布，检验 H0: λ = λ0
## ----------------------------------------------------------------------------
## 泊松分布的均值是 λ、方差也是 λ。当 n 较大时，
## 由中心极限定理，Z = √n(\bar{X} - λ0)/√λ0 近似服从标准正态分布。
## 所以仍然用 |Z| >= 1.96 作为拒绝规则。
## ============================================================================
## poisson distribution
m=1000                                
n=200                                  
alpha=0.05
lambda0=100                           
uq=qnorm(1-alpha/2)

prob=rep(0, m)
for (j in 1:m)
{
  ## rpois(n, lambda)：生成 n 个泊松随机数。
  x=rpois(n, lambda=lambda0)
  
  ## 构造 Z 统计量（均值已知、方差也已知，都是 λ0）。
  tobs=sqrt(n)*(mean(x)-lambda0)/sqrt(lambda0)
  prob[j]=(abs(tobs)>=uq)
}

error1=mean(prob)                   
error1.se=sqrt(error1*(1-error1)/m) 
c(error1, error1.se)


## ============================================================================
## 第二部分：检验的功效（Power）
## ----------------------------------------------------------------------------
## 功效 = 当 H0 确实不成立时，我们正确拒绝 H0 的概率。
## 例 1：正态分布，σ 已知，真实均值 μ = 0.5，但检验的是 H0: μ = 0。
##   这时 H0 不成立，拒绝比例就是功效。
## ============================================================================
## Empirical Power of a test  
## normal distribution with known variance
set.seed(999)
m=1000                                
n=50                                  
alpha=0.05
mu0=0                                 # 原假设里的均值
mu=0.5                                # 数据的真实均值（与 mu0 不同，所以 H0 不成立）
sigma=1 
uq=qnorm(1-alpha/2)

prob=rep(0, m)
for (j in 1:m)
{
  ## 注意这里用 mean=mu（真实均值），而不是 mu0。
  x=rnorm(n, mean=mu, sd=sigma)
  
  ## 仍按 H0: μ = mu0 构造统计量。
  tobs=sqrt(n)*(mean(x)-mu0)/sigma
  prob[j]=(abs(tobs)>=uq)
}

## 拒绝比例 = 功效，应该明显大于 alpha。
power=mean(prob)                   
power.se=sqrt(power*(1-power)/m) 
c(power, power.se)
## ============================================================================
## 功效例 2：正态分布，σ 未知，用 t 统计量
## ============================================================================## normal distribution with unknown sigma
set.seed(999)
m=1000                                
n=50                                 
alpha=0.05
mu0=0  
mu=0.5
sigma=1                               
tq=qt(1-alpha/2, df=n-1)

prob=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n, mean=mu, sd=sigma)
  tobs=sqrt(n)*(mean(x)-mu0)/sd(x)
  prob[j]=(abs(tobs)>=tq)
}
power=mean(prob)                   
power.se=sqrt(power*(1-power)/m) 
c(power, power.se)

## ============================================================================
## 功效例 3：让真实均值 μ 从 450 变到 650，看功效如何变化
## ----------------------------------------------------------------------------
## 思路：对每个 μ 都重复 m 次单侧 t 检验，算出拒绝比例（功效）。
## 预期：μ 越接近 500（原假设值），功效越接近 0.05；
##       μ 越大，功效越接近 1。这条曲线就是"功效函数"。
## ============================================================================
## normal distribution with unknown sigma
set.seed(999)
m=1000
n=20
alpha=0.05
mu0=500
mu=c(seq(450, 650, 10))            # 真实均值的候选值：450, 460, ..., 650
sigma=100

## M 是候选均值的个数。
M=length(mu)
power=rep(0, M)

for (i in 1:M) 
{
  ## 取出第 i 个真实均值。
  mu1=mu[i]
  
  ## pv 存放这一次 m 个 p 值。
  pv=rep(0, m)    
  for (j in 1:m) 
  {
    x=rnorm(n, mean=mu1, sd=sigma)
    ttest=t.test(x, alternative="greater", mu=mu0)
    pv[j]=ttest$p.value
  }
  
  ## 该 mu1 下的功效 = p 值小于 alpha 的比例。
  power[i]=mean(pv<alpha)
}

## 每个功效值的标准误。
power.se=sqrt(power*(1-power)/m)

## cbind 把两列数字拼成表格：左边功效，右边标准误。
cbind(power, power.se)

## 图 1：功效随真实均值变化的曲线。
jpeg("fig3.jpeg", height=800, width=800, quality = 100)
plot(mu, power)
abline(v = mu0, lty = 1)     # 竖线标出 H0 的均值 500
abline(h = 0.05, lty = 1)    # 横线标出 alpha = 0.05
dev.off()

## 图 2：带误差棒的版本（需要先安装 Hmisc 包）。
## errbar 会画出点估计加上下误差棒。
jpeg("fig4.jpeg", height=800, width=800, quality = 100)
library(Hmisc)  #for errbar
errbar(mu, power, yplus = power+1.96*power.se, yminus = power-1.96*power.se, xlab = bquote(theta))
lines(mu, power, lty=3)
detach(package:Hmisc)
dev.off()


## ============================================================================
## 功效例 4：泊松分布，让真实 λ 从 95 变到 105，看功效变化
## ============================================================================
## poisson distribution
set.seed(999)
m=1000                                
n=200                                  
alpha=0.05
lambda0=100                            # 原假设中的 λ
lambda=seq(95, 105, 1)                 # 真实 λ 的候选值
uq=qnorm(1-alpha/2)

M=length(lambda)
power=rep(0, M)
for (i in 1:M) 
{
  prob=rep(0, m)
  for (j in 1:m)
  {
    ## 用第 i 个真实 lambda 生成数据。
    x=rpois(n, lambda=lambda[i])
    
    ## 仍按 H0: λ = lambda0 构造统计量。
    tobs=sqrt(n)*(mean(x)-lambda0)/sqrt(lambda0)
    prob[j]=(abs(tobs)>=uq)
  }
  power[i]=mean(prob)   
}

power.se=sqrt(power*(1-power)/m)
cbind(power, power.se)

## 画功效曲线，并在 λ0 = 100 和 α = 0.05 处画参考线。
jpeg("fig5.jpeg", height=800, width=800, quality = 100)
plot(lambda, power)
abline(v = lambda0, lty = 1)
abline(h = alpha, lty = 1)
dev.off()


## ============================================================================
## 第三部分：常见"正态性检验"的使用方法
## ----------------------------------------------------------------------------
## 正态性检验的 H0 是"数据来自正态分布"：
##   p 值 > alpha → 不拒绝 H0（没有证据说它不是正态）；
##   p 值 < alpha → 拒绝 H0（有证据说明它不是正态）。
## 下面每个例子都先造一批数据，再用不同的检验函数看结果。
## ============================================================================

## ============================================================================
## 1) Kolmogorov-Smirnov 检验（KS 检验）
## ----------------------------------------------------------------------------
## 用法一：检验一组数据是否服从某个指定的分布。
##   ks.test(数据, "pnorm", mean=..., sd=...) 表示拿数据和正态分布比；
##   "pexp" 则代表指数分布。
## 用法二：检验两组数据是否来自同一个分布：ks.test(样本1, 样本2)
## ============================================================================
## power comparisons  
## Kolmogorov-Smirnov test

## 生成 100 个标准正态数据（真实情况确实是正态）。
data=rnorm(100, mean = 0, sd = 1)

## 和"标准正态 N(0,1)"比：应该得到较大的 p 值（不拒绝）。
ks.test(data, "pnorm", mean = 0, sd = 1)      # 检验样本是否来自标准正态分布

## 和"N(0.5,1)"比：分布不完全匹配，p 值可能较小。
ks.test(data, "pnorm", mean = 0.5, sd = 1)    # 检验样本是否来自均值为0.5的正态分布

## 生成指数分布数据，再和指数分布比（应该不拒绝）。
data=rexp(100, rate = 1)
ks.test(data, "pexp", rate=1)

## 两组独立样本的比较。
sample1=rnorm(100, mean = 0, sd = 1)
sample2=rnorm(100, mean = 1, sd = 1)

## 双样本 KS 检验：H0 为"两组来自同一分布"。
ks.test(sample1, sample2)                        # 检验两个样本是否来自同一分布

## 单侧版本：H1 为"sample1 随机地小于 sample2"。
ks.test(sample1, sample2, alternative = "less")  # 检验sample1是否随机小于sample2

## 不指定 mean/sd 时，默认与标准正态 N(0,1) 比较。
data=rnorm(100, mean = 0, sd =1)
ks.test(data, "pnorm")

## 数据实际是 N(0,4)，却拿去和 N(0,1) 比，应该被拒绝。
data=rnorm(100, mean = 0, sd =2)
ks.test(data, "pnorm", exact = T)

## 正确指定 sd=2 后，就不再拒绝 H0。
ks.test(data, "pnorm", mean = 0, sd = 2, exact = T)

## ============================================================================
## 2) Lilliefors 检验（正态性，但均值和方差未知）
## ----------------------------------------------------------------------------
## 普通的 KS 检验需要你事先知道均值和方差；
## Lilliefors 检验会自动用样本估计它们，因此更适合实际数据。
## 需要先安装并加载 nortest 包：install.packages("nortest")
## ============================================================================
## Lilliefors test
library(nortest)

## 正态数据：p 值应该较大，不拒绝 H0。
data=rnorm(100, mean = 0, sd = 2)
lillie.test(data)

## 均匀分布数据：应该拒绝"是正态"的 H0。
data=runif(100, 0, 1)
lillie.test(data)
detach(package:nortest)

## ============================================================================
## 3) Shapiro-Wilk 检验（最常用的正态性检验之一）
## ----------------------------------------------------------------------------
## 样本量不宜太大（一般 n <= 5000），适合小样本。
## ============================================================================
## Shapiro-Wilk test

## 正态数据：不拒绝。
data=rnorm(30, mean = 0, sd = 1)
shapiro.test(data)

## 指数数据（明显偏态）：应该拒绝。
data=rexp(30, rate = 1)
shapiro.test(data)

## ============================================================================
## 4) Anderson-Darling 检验
## ----------------------------------------------------------------------------
## 与 KS 类似，但对分布尾部的差异更敏感。同样需要 nortest 包。
## ============================================================================
## Anderson-Darling test
library(nortest)

data=rnorm(30, mean = 0, sd = 1)
ad.test(data)

data=rexp(30, rate = 1)
ad.test(data)
detach(package:nortest)

## ============================================================================
## 5) Energy 检验（多变量正态性检验）
## ----------------------------------------------------------------------------
## 前面的检验都是"一维数据"；Energy 检验可以处理多维数据。
## 数据必须写成矩阵或数据框，每一列是一个变量。
## R = 999 表示用 999 次置换来算 p 值。需要 energy 包。
## ============================================================================
## energy test
library(energy)

## 二维正态数据（应该不拒绝）。
data=matrix(rnorm(200), ncol=2) 
mvnorm.etest(data, R = 999)

## 三列分别来自正态、指数、均匀分布（混合分布，应该拒绝）。
data=cbind(rnorm(100), rexp(100), runif(100, -1, 1))
mvnorm.etest(data, R = 999)
detach(package:energy)


## ============================================================================
## 第四部分：比较五种正态性检验的功效
## ----------------------------------------------------------------------------
## 【数据生成方式（混合模型）】
##   每个观测值以概率 1-epsilon 来自 N(0,1)（正常值），
##   以概率 epsilon 来自 N(0,10²)（异常值/污染值）。
##   epsilon = 0 时数据完全正态，五种检验都应该只有约 5% 的拒绝率；
##   epsilon 变大时数据越来越偏离正态，"拒绝率"就是各自的功效，越高越好。
##
## 【结果矩阵 result】
##   共 11 行（epsilon = 0, 0.1, ..., 1.0），6 列：
##   epsilon 以及 KS、Lillie、SW、AD、Energy 五种检验的拒绝率。
##
## 【需要的包】nortest（Lilliefors / AD）、energy（Energy 检验）。
## ============================================================================
## power comparisons
library(nortest)
library(energy)

## m = 每个 epsilon 下重复多少次； n = 每次的样本量； alpha = 显著性水平
## 注：下面两行的行尾空格无意义，可以忽略
m=1000                                
n=30                                  
alpha=0.05

## 五个向量分别记录五种检验是否拒绝（1 = 拒绝，0 = 不拒绝）。
test1=test2=test3=test4=test5=rep(0, m)

## 结果表格：11 行 6 列。
result=matrix(0, 11, 6)
for (i in 0:10) 
{
  ## i 从 0 到 10，对应 epsilon = 0, 0.1, ..., 1.0。
  epsilon=i*0.1
  for (j in 1:m) 
    {
    ## sample(...)：每个样本以概率 epsilon 取 sd = 10，否则取 sd = 1。
    sigma=sample(c(1, 10), replace=TRUE, size=n, prob=c(1-epsilon, epsilon))
    
    ## 用各自的 sigma 生成 n 个正态数（均值都是 0）。
    x=rnorm(n, 0, sigma)

    ## 分别做五种检验，并记录 p 值是否小于 alpha。
    ## as.integer(...) 把 TRUE/FALSE 转成 1/0。
    test1[j]=as.integer(ks.test(x, "pnorm", exact=T)$p.value<alpha)
    test2[j]=as.integer(lillie.test(x)$p.value<alpha)
    test3[j]=as.integer(shapiro.test(x)$p.value<alpha)
    test4[j]=as.integer(ad.test(x)$p.value<alpha)
    test5[j]=as.integer(mvnorm.etest(x, R=200)$p.value<alpha)
  }
  
  ## 把 epsilon 和五种检验的拒绝比例存进第 i+1 行。
  result[i+1, ]=c(epsilon, mean(test1), mean(test2), mean(test3), mean(test4), mean(test5))
  
  ## 每算完一个 epsilon 就打印一行，方便观察进度。
  print(result[i+1, ])
}

## 给各列起名字，打印出来更易读。
colnames(result)=c("epsilon", "KS", "Lillie", "SW", "AD", "Energy")
print(result)

detach(package:nortest)
detach(package:energy)

## 画功效曲线：横轴 epsilon（污染比例），纵轴功效。
## 理想情况下 epsilon = 0 时曲线在 0.05 附近；epsilon 增大时曲线上升越快越好。
jpeg("fig6.jpeg", height=800, width=800, quality = 100)
plot(result[,1], result[,2], ylim = c(0, 1), type = "l",xlab = bquote(epsilon), ylab = "power")
lines(result[,1], result[,3], lty = 2, col="red")
lines(result[,1], result[,4], lty = 3, col="blue")
lines(result[,1], result[,5], lty = 4, col="pink")
lines(result[,1], result[,6], lty = 5, col="green")

## 画一条 y = alpha 的参考线。
abline(h = alpha, lty = 3)

## 图例：五种颜色/线型对应的检验名称。
legend("topright", 1, c("KS", "Lillie", "SW", "AD", "Energy"), 
       lty = 1:5, col=c("black","red", "blue", "pink", "green"), inset = 0.05)

## 关闭画板，保存图片。
dev.off()

