### 第6章习题（Ch6ex.pdf）解答
### 对应教材代码：
###   Ch61_MH.r           —— Metropolis-Hastings 方法: Rayleigh 分布 (sigma=4), 提议 chi-square(df = x_t)
###   Ch62_Metropolis.r   —— Metropolis 方法: 标准 Cauchy, 随机游走提议 N(x_t, b), b = 10
###   Ch63_Independence.r —— 独立抽样方法: 两正态混合模型后验
###
### 统一设置: 链长 m = 10000; 预热期 (burn-in) 丢弃前 20% (Rayleigh) 或 40% (Cauchy);
### 对每个样本生成器报告 4 个指标:
###   接受率        = 1 - 拒绝率                 (太低 => 链黏住不动)
###   lag-1 自相关  = corr(x_t, x_{t+1})         (越大 => 相邻样本越相依, 混合越差)
###   ESS           ≈ n_kept*(1-acf1)/(1+acf1)   (AR(1) 近似下的"有效样本量")
###   分位数平均偏差 mean|QM - QR|               (a = 0.05, 0.10, ..., 0.95, 避开噪声很大的极端尾部)
### 各抽样器的写法与章节代码保持一致 (for 循环 + 预生成 runif 做接受判定).


## ============================================================
## 公共函数
## ============================================================

## Rayleigh 密度 f(x) = (x/sigma^2)*exp(-x^2/(2*sigma^2)), x >= 0 (同 Ch61_MH.r)
f_rayleigh=function(x, sigma)
{
  stopifnot(sigma>0)
  if(any(x<0)) return(0)
  (x/sigma^2)*exp(-x^2/(2*sigma^2))
}

## 统一的表现指标:
##   res  = list(x = 链, reject = 拒绝率)  (各抽样函数的返回值)
##   burn = 预热期比例 (丢掉前 burn*m 个)
##   Qfun = 目标分布的分位数函数, 如 function(a) 2*sqrt(-2*log(1-a))
perf=function(res, burn, Qfun)
{
  m=length(res$x)
  y=res$x[(floor(burn*m)+1):m]                   # 去掉预热期后的样本
  a=seq(0.05, 0.95, by=0.05)                     # 分位点网格 (不含两端极端分位点)
  QR=Qfun(a)                                     # 理论分位数
  QM=quantile(y, a)                              # 样本分位数
  acf1=acf(y, lag.max=1, plot=FALSE)$acf[2]      # lag-1 自相关
  list(accept=1-res$reject,
       acf1=acf1,
       ess=length(y)*(1-acf1)/(1+acf1),          # AR(1) 近似的有效样本量
       dev=mean(abs(QM-QR)),                     # 分位数平均偏差
       QR=QR, QM=QM, y=y)
}


## ============================================================
## 题1：Rayleigh 分布 f(x) = x/sigma^2 * exp(-x^2/(2*sigma^2)),  x >= 0
##   (1) 设置 sigma = 2, 用 Ch61_MH.r 的 MH 方法抽样
##       (提议分布 y | x_t ~ chi-square(df = x_t));
##   (2) 例1 设置了 sigma = 4, 比较例1 与 (1) 中 MH 样本生成器的表现.
## ============================================================

## 题1/题2 用的 MH 抽样器 (结构与 Ch61_MH.r 完全一致, 只是 sigma 可调)
mh_rayleigh_chisq=function(sigma, m=10000, seed=111)
{
  set.seed(seed)
  x=rep(0, m)
  x[1]=rchisq(1, df=1)                           # 初值
  k=0                                            # 拒绝次数
  u=runif(m)
  for (i in 2:m)
  {
    xt=x[i-1]
    y=rchisq(1, df=xt)                           # 提议: chi-square(df = x_t)
    num=f_rayleigh(y, sigma)*dchisq(xt, df=y)    # f(y) * q(x_t|y)  (反向提议密度)
    den=f_rayleigh(xt, sigma)*dchisq(y, df=xt)   # f(x_t) * q(y|x_t) (正向提议密度)
    if (u[i]<=num/den) {x[i]=y} else {x[i]=xt; k=k+1}
  }
  list(x=x, reject=k/m)
}

## ---- 题1(1): sigma = 2 ----
## Rayleigh 分位数函数 F^{-1}(a) = sigma*sqrt(-2*log(1-a)), 取 sigma = 2
res1=mh_rayleigh_chisq(sigma=2)
rt1=perf(res1, burn=0.2, Qfun=function(a) 2*sqrt(-2*log(1-a)))

## ---- 题1(2): sigma = 4 (Ch61_MH.r 例1 的设置) ----
res2=mh_rayleigh_chisq(sigma=4)
rt2=perf(res2, burn=0.2, Qfun=function(a) 4*sqrt(-2*log(1-a)))

cat("题1 (MH, 提议 chi-square(df = x_t)) 结果:\n")
cat(sprintf("  sigma=2 : 接受率 = %.3f,  acf1 = %.3f,  ESS = %4.0f,  分位数平均偏差 = %.4f\n",
            rt1$accept, rt1$acf1, rt1$ess, rt1$dev))
cat(sprintf("  sigma=4 : 接受率 = %.3f,  acf1 = %.3f,  ESS = %4.0f,  分位数平均偏差 = %.4f\n",
            rt2$accept, rt2$acf1, rt2$ess, rt2$dev))

## 用样本均值/中位数核对抽样是否正确:
## Rayleigh 理论值 E X = sigma*sqrt(pi/2), 中位数 = sigma*sqrt(2*log(2))
cat(sprintf("  sigma=2: 样本均值 %.4f (真值 %.4f), 样本中位数 %.4f (真值 %.4f)\n",
            mean(rt1$y), 2*sqrt(pi/2), median(rt1$y), 2*sqrt(2*log(2))))
cat(sprintf("  sigma=4: 样本均值 %.4f (真值 %.4f), 样本中位数 %.4f (真值 %.4f)\n",
            mean(rt2$y), 4*sqrt(pi/2), median(rt2$y), 4*sqrt(2*log(2))))


## ============================================================
## 题2：构造提议分布 g(.|x_t) 为 Gamma(shape = x_t, rate = 1),
##      即 y | x_t ~ Gamma(x_t, 1), 用 MH 方法从 Rayleigh 分布抽样,
##      并与第1题 (chi-square(df = x_t) 提议) 的生成器比较.
##  接受率 alpha = [f(y)*dgamma(x_t, shape=y, rate=1)]
##                 / [f(x_t)*dgamma(y, shape=x_t, rate=1)]
## ============================================================

## 题2 的 MH 抽样器 (仅把提议分布换成 Gamma(shape = x_t, rate = 1))
mh_rayleigh_gamma=function(sigma, m=10000, seed=111)
{
  set.seed(seed)
  x=rep(0, m)
  x[1]=rchisq(1, df=1)                           # 初值 (同题1)
  k=0
  u=runif(m)
  for (i in 2:m)
  {
    xt=x[i-1]
    y=rgamma(1, shape=xt, rate=1)                # 提议: Gamma(shape = x_t, rate = 1)
    num=f_rayleigh(y, sigma)*dgamma(xt, shape=y, rate=1)    # f(y) * q(x_t|y)
    den=f_rayleigh(xt, sigma)*dgamma(y, shape=xt, rate=1)   # f(x_t) * q(y|x_t)
    if (u[i]<=num/den) {x[i]=y} else {x[i]=xt; k=k+1}
  }
  list(x=x, reject=k/m)
}

res3=mh_rayleigh_gamma(sigma=2)
rt3=perf(res3, burn=0.2, Qfun=function(a) 2*sqrt(-2*log(1-a)))

res4=mh_rayleigh_gamma(sigma=4)
rt4=perf(res4, burn=0.2, Qfun=function(a) 4*sqrt(-2*log(1-a)))

cat("\n题2 (提议 Gamma(shape = x_t, rate = 1)) 与题1 (提议 chi-square(df = x_t)) 对比:\n")
cat(sprintf("  sigma=2, chi-square 提议: 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt1$accept, rt1$acf1, rt1$ess, rt1$dev))
cat(sprintf("  sigma=2, Gamma(x_t, 1)  : 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt3$accept, rt3$acf1, rt3$ess, rt3$dev))
cat(sprintf("  sigma=4, chi-square 提议: 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt2$accept, rt2$acf1, rt2$ess, rt2$dev))
cat(sprintf("  sigma=4, Gamma(x_t, 1)  : 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt4$accept, rt4$acf1, rt4$ess, rt4$dev))


## ============================================================
## 题3：生成平稳分布为标准 Cauchy  f(x) = 1/(pi*(1+x^2))  的 Markov 链
##   (1) Metropolis 方法: 随机游走提议 y = x_t + N(0, b^2), b = 10
##       (同 Ch62_Metropolis.r 的例题设置);
##   (2) 独立抽样方法: 提议分布取 g = Cauchy(0, 2) (与 x_t 无关);
##   (3) 比较两种生成器的表现.
## ============================================================

## (1) Metropolis 随机游走 (同 Ch62_Metropolis.r, b = 10)
mh_cauchy_rw=function(m=10000, b=10, seed=111)
{
  f=function(x) 1/(pi*(1+x^2))
  set.seed(seed)
  x=rep(0, m)
  x[1]=rnorm(1, mean=0, sd=b)                    # 初值
  k=0
  u=runif(m)
  for (i in 2:m)
  {
    xt=x[i-1]
    y=rnorm(1, mean=xt, sd=b)                    # 随机游走提议 y = x_t + N(0, b^2)
    if (u[i]<=f(y)/f(xt)) {x[i]=y} else {x[i]=xt; k=k+1}
  }
  list(x=x, reject=k/m)
}

## (2) 独立抽样: 提议 y ~ Cauchy(0, 2), 与链的当前位置 x_t 无关
##     为什么选 Cauchy(0, 2) 作为提议分布:
##     * 目标 Cauchy 的尾部 ~ x^(-2). 若提议分布尾部更轻 (如正态分布),
##       则 f/g 在尾部无界, 链在大值处会被拒绝/停滞, 表现很差;
##     * 取同族 (重尾) 但更宽的 Cauchy(0, 2): f(x)/g(x) 有界
##       (|x| -> Inf 时趋于 1/2), 且与目标重叠充分, 接受率高;
##     * 独立性抽样的接受率 r = [f(y)*g(x_t)] / [f(x_t)*g(y)],
##       注意 g(x_t)/g(y) 不能像对称提议那样约掉.
ind_cauchy=function(m=10000, s=2, seed=111)
{
  f=function(x) dcauchy(x)                       # 目标: 标准 Cauchy(0, 1)
  g=function(x) dcauchy(x, scale=s)              # 提议: Cauchy(0, s)
  set.seed(seed)
  x=rep(0, m)
  x[1]=rcauchy(1, scale=s)                       # 初值 ~ g
  k=0
  u=runif(m)
  for (i in 2:m)
  {
    xt=x[i-1]
    y=rcauchy(1, scale=s)                        # 每次独立地从 g 抽候选值, 不看 x_t
    r=f(y)*g(xt)/(f(xt)*g(y))                    # 接受率 = [f(y)*g(x_t)]/[f(x_t)*g(y)]
    if (u[i]<=r) {x[i]=y} else {x[i]=xt; k=k+1}
  }
  list(x=x, reject=k/m)
}

## ---- 题3(3): 两种生成器对比 ----
res5=mh_cauchy_rw()
rt5=perf(res5, burn=0.4, Qfun=qcauchy)           # 标准 Cauchy 分位数直接用 qcauchy()

res6=ind_cauchy(s=2)
rt6=perf(res6, burn=0.4, Qfun=qcauchy)

cat("\n题3 (目标: 标准 Cauchy) 两种生成器对比:\n")
cat(sprintf("  (1) Metropolis 随机游走 (b=10): 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt5$accept, rt5$acf1, rt5$ess, rt5$dev))
cat(sprintf("  (2) 独立抽样 Cauchy(0,2) 提议 : 接受率 = %.3f, acf1 = %.3f, ESS = %4.0f, 偏差 = %.4f\n",
            rt6$accept, rt6$acf1, rt6$ess, rt6$dev))

## 用分位数核对抽样正确性 (标准 Cauchy 的理论: 中位数 0, Q1 = -1, Q3 = 1)
cat(sprintf("  理论 : Q1 = %7.4f, median = %.4f, Q3 = %7.4f\n",
            qcauchy(0.25), qcauchy(0.5), qcauchy(0.75)))
cat(sprintf("  RW   : Q1 = %7.4f, median = %.4f, Q3 = %7.4f\n",
            quantile(rt5$y, 0.25), median(rt5$y), quantile(rt5$y, 0.75)))
cat(sprintf("  indep: Q1 = %7.4f, median = %.4f, Q3 = %7.4f\n",
            quantile(rt6$y, 0.25), median(rt6$y), quantile(rt6$y, 0.75)))


## ============================================================
## 作图: QQ 图与轨迹图
## ============================================================

## ---- 图1: 题1/题2 的 QQ 图 (两种提议分布, sigma=2 与 sigma=4) ----
a2=seq(0.005, 0.995, by=0.01)                    # QQ 图用的分位点网格 (比指标用得更密)
QR2=2*sqrt(-2*log(1-a2))
QR4=4*sqrt(-2*log(1-a2))

QM1=quantile(rt1$y, a2); QM3=quantile(rt3$y, a2) # sigma=2: chisq 提议 / Gamma 提议
QM2=quantile(rt2$y, a2); QM4=quantile(rt4$y, a2) # sigma=4: chisq 提议 / Gamma 提议

jpeg("fig_ch6ex_qq_rayleigh.jpeg", height=800, width=1600, quality = 100)
par(mfrow=c(1,2))
plot(QR2, QM1, main="sigma=2", xlab="Rayleigh Quantiles", ylab="Sample Quantiles",
     ylim=range(c(QM1, QM3)), col="blue", pch=1)
points(QR2, QM3, col="red", pch=3)
abline(0, 1)
legend("topleft", legend=c("chi-square(df=x_t)", "Gamma(x_t, 1)"), col=c("blue","red"), pch=c(1,3))
plot(QR4, QM2, main="sigma=4", xlab="Rayleigh Quantiles", ylab="Sample Quantiles",
     ylim=range(c(QM2, QM4)), col="blue", pch=1)
points(QR4, QM4, col="red", pch=3)
abline(0, 1)
legend("topleft", legend=c("chi-square(df=x_t)", "Gamma(x_t, 1)"), col=c("blue","red"), pch=c(1,3))
dev.off()

## ---- 图2: 题3 的 QQ 图 (Metropolis RW vs 独立抽样) ----
QRc=qcauchy(a2)
QM5=quantile(rt5$y, a2); QM6=quantile(rt6$y, a2)

jpeg("fig_ch6ex_qq_cauchy.jpeg", height=800, width=800, quality = 100)
plot(QRc, QM5, xlab="Cauchy Quantiles", ylab="Sample Quantiles", main="",
     ylim=range(c(QM5, QM6)), col="blue", pch=1)
points(QRc, QM6, col="red", pch=3)
abline(0, 1)
legend("topleft", legend=c("Metropolis RW (b=10)", "Independence Cauchy(0,2)"),
       col=c("blue","red"), pch=c(1,3))
dev.off()

## ---- 图3: 题3 的轨迹图对比 (只画前 2000 步, 看得清局部行为) ----
jpeg("fig_ch6ex_trace_cauchy.jpeg", height=1600, width=4000, quality = 100)
par(mfrow=c(2,1))
plot(res5$x[1:2000], type="l", xlab="t", ylab="x_t", main="Metropolis RW (b=10)")
plot(res6$x[1:2000], type="l", xlab="t", ylab="x_t", main="Independence, Cauchy(0,2)")
dev.off()


## ============================================================
## 结果小结 (m = 10000, 种子固定, 可复现)
## ============================================================
## 题1 (Rayleigh, 提议 chi-square(df = x_t)):
##   sigma=2: 接受率 0.480, acf1 0.698, ESS ≈ 1424, 分位数平均偏差 0.0562;
##   sigma=4: 接受率 0.592, acf1 0.752, ESS ≈ 1133, 分位数平均偏差 0.0456.
##   两个链的 QQ 图都贴近对角线, 样本均值/中位数与理论值接近 => 抽样正确;
##   sigma=4 的接受率更高, 但相邻样本相关也略强, ESS 反而稍低,
##   两者总体表现接近. (接受率不是唯一指标, 还要看自相关/ESS 与 QQ 图.)
##
## 题2 (提议换成 Gamma(shape = x_t, rate = 1)):
##   sigma=2: 接受率 0.599 (题1: 0.480), acf1 0.738 (0.698), ESS ≈ 1208 (1424),
##            分位数平均偏差 0.0180 (0.0562);
##   sigma=4: 接受率 0.694 (0.592), acf1 0.823 (0.752), ESS ≈ 776 (1133),
##            分位数平均偏差 0.1935 (0.0456).
##   => 两个提议的均值都是 x_t, 但 chi-square(x_t) 方差 2*x_t, Gamma(x_t,1) 方差 x_t,
##      后者步长更小所以更容易被接受; 然而接受率高不等于表现好:
##      它的 lag-1 自相关更大、有效样本量更低, sigma=4 时 QQ 图尾部也偏离更多.
##
## 题3 (标准 Cauchy):
##   (1) Metropolis 随机游走 b=10: 接受率 0.272, acf1 0.947, ESS ≈ 162,
##       分位数平均偏差 0.1967; 轨迹图上有大量连续拒绝造成的"平的一段", 链很黏;
##       QQ 图两端明显偏离对角线 (样本分位数不够极端) => 尾部探索很差.
##   (2) 独立抽样 Cauchy(0,2): 接受率 0.730, acf1 ≈ 0.001, ESS ≈ 5988,
##       分位数平均偏差 0.0641; 相邻样本几乎独立, QQ 图与标准 Cauchy 吻合得更好.
##   => 独立抽样器明显优于 b=10 的随机游走 Metropolis 生成器
##      (b=10 相对 Cauchy 主体量级太大, 接受率低; b 变小只是折中的改善,
##       随机游走提议很难同时兼顾"尾部跳得动"与"主体接受率高").

