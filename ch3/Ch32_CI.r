###############################################################################
## 第3章 区间估计（Confidence Interval）—— 用模拟检查置信区间好不好
##
## 【什么是置信区间？】
##   点估计只给一个数（比如用样本均值估 μ），但每次抽样结果都会变。
##   置信区间则给一个范围 [下限, 上限]，并声称"真值有 95% 的概率落在这个范围"
##   （更准确的说法：重复抽样很多次，约有 95% 的区间会包含真值）。
##
## 【怎么判断一个置信区间好不好？】
##   1) 覆盖率（coverage）：重复抽 1000 次，看有多少次区间真的包含了真值，
##      应该接近 1-alpha（比如 95%）。
##   2) 平均长度：在覆盖率相同的前提下，区间越短越精确。
##
## 【本文件做什么？】
##   对常见的几种参数（均值、方差、比例、两总体之差等），
##   重复模拟 1000 次，算出覆盖率和平均长度，验证课本公式。
##
## 【读代码前记住】
##   m = 重复模拟次数（相当于重复做 1000 次实验）
##   n = 每次实验的样本量
##   alpha = 显著性水平，0.05 对应 95% 置信区间
###############################################################################

## ============================================================================
## 情形 1：正态总体，估计均值 μ，已知标准差 σ
## ----------------------------------------------------------------------------
## 公式：\bar{X} ± z_{1-α/2} · σ/√n
##   ｜\bar{X} 是样本均值；z_{1-α/2} 是标准正态的 97.5% 分位数（约 1.96）；
##   ｜σ/√n 是均值的标准误。
## ============================================================================
## 区间估计
## confidence interval of normal distribution(mu with sigma is known)
set.seed(999)                         # 固定随机种子，让结果可重复
m=1000                                ## 模拟次数（重复做 1000 次实验）
n=50                                  ## 每次实验的样本量
alpha=0.05                            ## 置信水平为 1-alpha（即 95%）
mu=0                                  ## 均值真值
sigma=1                               ## 标准差真值（已知）

## qnorm(1-alpha/2) = qnorm(0.975) ≈ 1.96，是置信区间公式里的系数。
uq=qnorm(1-alpha/2)

## ci1 是一个 1000 行 2 列的表格，每行存一个区间的下限和上限。
ci1=matrix(0, nrow=m, ncol=2)

## prob1 记录每一次的区间是否覆盖了真值（1 = 覆盖，0 = 没覆盖）。
prob1=rep(0, m)

for (j in 1:m)
{
  ## 生成 n 个正态样本。
  x=rnorm(n, mean=mu, sd=sigma)
  
  ## 算样本均值。
  barx=mean(x)
  
  ## 置信区间：均值 ± 1.96×σ/√n。ci1[j, 1] 是下限，ci1[j, 2] 是上限。
  ci1[j, 1]=barx-uq*sigma/sqrt(n)
  ci1[j, 2]=barx+uq*sigma/sqrt(n)
  
  ## 判断真值 mu 是否落在这个区间里：& 表示"且"，两边都成立才是 TRUE。
  prob1[j]=(mu>=ci1[j, 1]&mu<=ci1[j, 2])
}

## 覆盖率：1000 次中有多少次包含了真值，应该接近 0.95。
prob.est=mean(prob1)                   ## 覆盖率

## 平均区间长度：每个区间的宽度 = 上限 - 下限，再求平均；越小越精确。
inter.est=mean(ci1[, 2]-ci1[, 1])      ## 平均长度

c(prob.est, inter.est)


## ============================================================================
## 情形 2：正态总体，估计均值 μ，但标准差 σ 未知
## ----------------------------------------------------------------------------
## 公式：\bar{X} ± t_{1-α/2, n-1} · s/√n
##   这时用样本标准差 s 代替 σ，同时用 t 分布（而不是正态分布）做系数。
## ============================================================================
## confidence interval of normal distribution(mu with sigma is unknown)
set.seed(999)
m=1000                                 ## 模拟次数
n=50                                   ## 样本量
alpha=0.05                             ## 置信水平为1-alpha
mu=0                                   ## 均值真值
sigma=1                                ## 标准差真值（模拟时用于生成数据，但估计时不用）

## qt(1-alpha/2, df=n-1)：t 分布的 97.5% 分位数，自由度 df = n-1。
tq=qt(1-alpha/2, df=n-1)

ci2=matrix(0, nrow=m, ncol=2)
prob2=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n, mean=mu, sd=sigma)
  barx=mean(x)
  
  ## sd(x) 是样本标准差 s（R 会自动除以 n-1）。
  sx=sd(x)
  
  ## 用 s 代替 σ，用 t 分位数代替 1.96。
  ci2[j, 1]=barx-tq*sx/sqrt(n)
  ci2[j, 2]=barx+tq*sx/sqrt(n)
  prob2[j]=(mu>=ci2[j, 1]&mu<=ci2[j, 2])
}
prob.est=mean(prob2)                   ## 覆盖率
inter.est=mean(ci2[, 2]-ci2[, 1])      ## 平均长度
c(prob.est, inter.est)


## ============================================================================
## 情形 3：正态总体，估计方差 σ²（均值 μ 未知）
## ----------------------------------------------------------------------------
## 公式：[(n-1)s² / χ²_{1-α/2, n-1},  (n-1)s² / χ²_{α/2, n-1}]
##   注意：分母大的分位数放左边（得到下限），分母小的放右边（得到上限）。
## ============================================================================
## confidence interval of normal distribution(sigma^2)
set.seed(999)
m=1000                               
n=50                                
alpha=0.05                             
mu=0                                   
sigma=1              

## qchisq(概率, df) 是卡方分布的分位数。
## cq1 是 97.5% 分位数（较大），cq2 是 2.5% 分位数（较小）。
cq1=qchisq(1-alpha/2, df=n-1)
cq2=qchisq(alpha/2, df=n-1)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n, mean=mu, sd=sigma)
  barx=mean(x)
  
  ## var(x) 是样本方差 s²。
  s2x=var(x)
  
  ## 下限用大分位数 cq1 去除，上限用小分位数 cq2 去除。
  ci[j, 1]=(n-1)*s2x/cq1
  ci[j, 2]=(n-1)*s2x/cq2
  
  ## 判断真值 sigma² 是否落在区间里。
  prob[j]=(sigma^2>=ci[j, 1]&sigma^2<=ci[j, 2])
}
prob.est=mean(prob)                   
inter.est=mean(ci[, 2]-ci[, 1])      
c(prob.est, inter.est)


## ============================================================================
## 画图：覆盖率随模拟次数的变化曲线
## ----------------------------------------------------------------------------
## 【说明】
##   这里用的是上面最后一个 prob（即方差置信区间的覆盖记录）。
##   cumsum(prob) 是累加和：前 t 次里一共有多少次覆盖。
##   除以次数 1:m 就是"前 t 次的覆盖率"。
##   随着模拟次数增加，曲线应该逐渐靠近 0.95。
##
## 【提示】把上面的 m 改成 100000 再运行，曲线会更平滑。
## ============================================================================
## plot the confidence level curve
## 上述程序设置m=100000
jpeg("fig1.jpeg", height=800, width=1200, quality = 100)

## cumsum(prob)/1:m：逐个计算前 1 次、前 2 次、…、前 m 次的覆盖率。
cov.rate<-cumsum(prob)/1:m

## 横轴从第 2 次开始（第 1 次只有一个点，意义不大），纵轴是覆盖率。
plot(2:m, cov.rate[-1], type="l")

## 画一条水平线 y = 0.95 作为目标值。
abline(h=0.95)
dev.off()


## ============================================================================
## 情形 4：估计比例 p（比如产品合格率、支持率）
## ----------------------------------------------------------------------------
## 公式：\hat{p} ± z_{1-α/2} · √(\hat{p}(1-\hat{p})/n)
##   这里每个样本是 0 或 1（伯努利），rbinom(n, 1, p) 就是抽 n 个 0/1 数据。
## ============================================================================
## confidence interval of proportion
m=1000
n=50
alpha=0.05
p=0.2           # 真实比例

uq=qnorm(1-alpha/2)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  ## rbinom(n, size=1, prob=p)：抽 n 个 0/1 数据（1 的概率为 p）。
  x=rbinom(n, size=1, prob=p)
  
  ## 样本比例 = 0/1 数据的平均。
  barx=mean(x)
  
  ## 比例的标准误：√(p̂(1-p̂)/n)。
  sx=sqrt(barx*(1-barx)/n)
  
  ci[j, 1]=barx-uq*sx
  ci[j, 2]=barx+uq*sx
  prob[j]=(p>=ci[j, 1]&p<=ci[j, 2])
}
prob.est=mean(prob)
inter.est=mean(ci[, 2]-ci[, 1])
c(prob.est, inter.est)

## ============================================================================
## 情形 5：两个正态总体均值之差 μ1 - μ2，假定方差相等
## ----------------------------------------------------------------------------
## 公式：(\bar{X} - \bar{Y}) ± t_{1-α/2, n1+n2-2} · √(s_w²(1/n1 + 1/n2))
##   其中 s_w² 是"合并方差"，用两组样本方差加权平均：
##       s_w² = [(n1-1)s1² + (n2-1)s2²] / (n1+n2-2)
## ============================================================================
## confidence interval of two normal distributions(equal variances)
m=1000                                 
n1=50 
n2=50  
alpha=0.05     
mu1=0
mu2=0.2
sigma1=1
sigma2=1                       

## t 分布自由度 = n1 + n2 - 2
tq=qt(1-alpha/2, df=n1+n2-2)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  ## 分别从两个正态总体抽样。
  x=rnorm(n1, mean=mu1, sd=sigma1)
  y=rnorm(n2, mean=mu2, sd=sigma2)
  
  ## 两组的均值与方差。
  barx=mean(x)
  s2x=var(x)
  bary=mean(y)
  s2y=var(y)
  
  ## 合并方差 s_w²。
  s2w=((n1-1)*s2x+(n2-1)*s2y)/(n1+n2-2)
  
  ## 差值 ± t 分位数 × 标准误。
  ci[j, 1]=(barx-bary)-tq*sqrt(s2w*(1/n1+1/n2))
  ci[j, 2]=(barx-bary)+tq*sqrt(s2w*(1/n1+1/n2))
  
  ## 真值是 mu1 - mu2。
  prob[j]=((mu1-mu2)>=ci[j, 1]&(mu1-mu2)<=ci[j, 2])
}
prob.est=mean(prob)                   
inter.est=mean(ci[, 2]-ci[, 1])      
c(prob.est, inter.est)


## ============================================================================
## 情形 6：两个正态总体均值之差 μ1 - μ2，假定方差不相等
## ----------------------------------------------------------------------------
## 公式：(\bar{X} - \bar{Y}) ± z_{1-α/2} · √(s1²/n1 + s2²/n2)
##   这里直接用 1.96（正态分位数），不再用合并方差。
## ============================================================================
## confidence interval of two normal distributions(unequal variances)
m=1000                                 
n1=50 
n2=50
alpha=0.05     
mu1=0
mu2=0.2
sigma1=1
sigma2=3                          # 这一组方差明显更大
uq=qnorm(1-alpha/2)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n1, mean=mu1, sd=sigma1)
  y=rnorm(n2, mean=mu2, sd=sigma2)
  
  barx=mean(x)
  s2x=var(x)
  bary=mean(y)
  s2y=var(y)

  ## 两个方差各自除以自己的样本量，再相加，然后开根号。
  ci[j, 1]=(barx-bary)-uq*sqrt(s2x/n1+s2y/n2)
  ci[j, 2]=(barx-bary)+uq*sqrt(s2x/n1+s2y/n2)
  prob[j]=((mu1-mu2)>=ci[j, 1]&(mu1-mu2)<=ci[j, 2])
}
prob.est=mean(prob)                   
inter.est=mean(ci[, 2]-ci[, 1])      
c(prob.est, inter.est)


## ============================================================================
## 情形 7：两个正态总体方差之比 σ1²/σ2²
## ----------------------------------------------------------------------------
## 公式：[(s1²/s2²)/F_{1-α/2},  (s1²/s2²)/F_{α/2}]
##   其中自由度分别为 n1-1 和 n2-1。
## ============================================================================
## confidence interval of two normal distributions(sigma1^2/sigma2^2)
m=1000                                 
n1=50 
n2=50
alpha=0.05     
mu1=0
mu2=0.2
sigma1=1
sigma2=2                         

## qf(概率, df1, df2)：F 分布的分位数。
fq1=qf(1-alpha/2, df1=n1-1, df2=n2-1)
fq2=qf(alpha/2, df1=n1-1, df2=n2-1)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  x=rnorm(n1, mean=mu1, sd=sigma1)
  y=rnorm(n2, mean=mu2, sd=sigma2)
  s2x=var(x)
  s2y=var(y)
  
  ## 方差比的取值中心是 s1²/s2²，除以大分位数得下限，除以小分位数得上限。
  ci[j, 1]=(s2x/s2y)/fq1
  ci[j, 2]=(s2x/s2y)/fq2
  
  ## 真值是 sigma1²/sigma2²。
  prob[j]=((sigma1^2/sigma2^2)>=ci[j, 1]&(sigma1^2/sigma2^2)<=ci[j, 2])
}
prob.est=mean(prob)                   
inter.est=mean(ci[, 2]-ci[, 1])      
c(prob.est, inter.est)

## ============================================================================
## 情形 8：两个总体比例之差 p1 - p2
## ----------------------------------------------------------------------------
## 公式：(\hat{p}1 - \hat{p}2) ± z_{1-α/2} · √(\hat{p}1(1-\hat{p}1)/n1 + \hat{p}2(1-\hat{p}2)/n2)
## ============================================================================
## confidence interval of two proportions 
m=1000
n1=200
n2=300
alpha=0.05
p1=0.2
p2=0.5
uq=qnorm(1-alpha/2)

ci=matrix(0, nrow=m, ncol=2)
prob=rep(0, m)
for (j in 1:m)
{
  ## 两组都是 0/1 数据。
  x=rbinom(n1, size=1, prob=p1)
  y=rbinom(n2, size=1, prob=p2)
  
  ## 各自的样本比例及其方差估计。
  barx=mean(x)
  s2x=barx*(1-barx)/n1
  bary=mean(y)
  s2y=bary*(1-bary)/n2
  
  ## 比例之差 ± 1.96 × 联合标准误。
  ci[j, 1]=(barx-bary)-uq*sqrt(s2x+s2y)
  ci[j, 2]=(barx-bary)+uq*sqrt(s2x+s2y)
  
  ## 真值是 p1 - p2。
  prob[j]=((p1-p2)>=ci[j, 1]&(p1-p2)<=ci[j, 2])
}
prob.est=mean(prob)
inter.est=mean(ci[, 2]-ci[, 1])
c(prob.est, inter.est)

