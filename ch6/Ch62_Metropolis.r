setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch6/")

# NoteBook_20261214_Page20
## ===========================================================================
## 例2: Metropolis 方法 —— 从标准 Cauchy 分布抽样
##  ---------------------------------------------------------------------------
##  目标分布: 标准 Cauchy 分布, 密度 f(x) = 1/(pi*(1+x^2)), x ∈ (-Inf, +Inf).
##  提议分布: 随机游走 (random walk) 提议
##      y = x_t + N(0, b^2),  即 y | x_t ~ N(x_t, b).
##  因为正态提议对称 (q(y|x_t) = q(x_t|y)), 接受率中提议密度比值相消:
##      alpha(x_t, y) = f(y) / f(x_t),
##  这就是通常说的 Metropolis 方法 (MH 方法在对称提议下的特例).
##  更新规则: 抽 u ~ U(0,1); 若 u <= alpha 则接受 y, 否则链原地不动.
##  步长 b = 10 相对 Cauchy 的主体量级 (|x| ~ 1) 是很大的跳跃, 所以接受率
##  偏低、相邻样本相关性强 (见运行结果的拒绝率与轨迹图).
## ===========================================================================

## 标准 Cauchy 密度函数
f=function(x) 
{
  return(1/(pi*(1+x^2)))
}

## ---- 初始化 ----
set.seed(111)               # 固定随机种子, 结果可复现
m=10000                     # 链长
b=10                        # 随机游走提议的标准差 (步长尺度)
x=rep(0, m)                 # x[i] 存第 i 步的链状态
x[1]=rnorm(1, mean=0, sd=b) # 初值 x_1: 从 N(0, b^2) 抽一个数
k=0                         # 拒绝次数计数器
u=runif(m)                  # 一次性预生成 m 个 U(0,1), 供每步接受判定使用

## ---- Metropolis 迭代: 从第 2 步到第 m 步 ----
for (i in 2:m) 
{
  xt=x[i-1]                       # 当前状态 x_t
  y=rnorm(1, mean=xt, sd=b)       # 提议: y = x_t + N(0, b^2) 的随机游走
  num=f(y)                        # 分子: f(y) (对称提议, q 的比值相消)
  den=f(xt)                       # 分母: f(x_t)
  
  if (u[i]<=num/den)              # u <= alpha 则接受
  {
    x[i]=y                        # 接受候选值
  }
  else 
  {
    x[i]=xt                       # 拒绝, 原地不动
    k=k+1                         # 拒绝次数加 1
  }
}
print(k)                          # 拒绝总次数
print(k/m)                        # 拒绝率 (接受率 = 1 - k/m)


## ---- 轨迹图: 检查链的收敛与混合 ----
## full chain: 全链 —— 链从初值游走到 Cauchy 主体区间的过程;
## (Cauchy 重尾, 链偶尔会长时间停在远处的大数上, 这是目标分布本身的特性)
index=1:m      
jpeg("fig6.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## burn-in: 丢掉前 40% 的预热期 (步长 b=10 很大, 预热期取长一点更保险)
index=(0.4*m+1):m        
jpeg("fig7.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## tail: 最后 10% 的局部轨迹
index=(0.9*m+1):m       
jpeg("fig8.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## ---- 分位数比较 + QQ 图: 与标准 Cauchy 的理论分布对照 ----
## 注: 下面标题 "Rayleigh quantiles ..." 是把例1 的代码复制过来时留下的,
##     本例目标分布实际是标准 Cauchy, 分位数用 R 自带的 qcauchy() 计算.
## Rayleigh quantiles and QQ plot
index=(0.4*m+1):m                             
y=x[index]                                    # 去掉预热期后的链样本

a=seq(from=0.005, to=0.995, by=0.01)          # 分位点网格
QR=qcauchy(a)                                 # 标准 Cauchy 理论分位数
QM=quantile(y, a)                             # 样本分位数
print(cbind(QR, QM))                          # 两列并排对照

## 直方图 (密度刻度) + 标准 Cauchy 密度曲线
jpeg("fig9.jpeg", height=800, width=800, quality = 100)
hist(y, breaks="scott", main="", xlab="", freq=FALSE)
lines(QR, dcauchy(QR))                        # 叠加理论密度 1/(pi*(1+x^2))
dev.off()

## QQ 图: 横轴理论分位数, 纵轴样本分位数, 参考线 y = x
## 注: xlab 里写成 "Rayleigh Quantiles" 同样是复制例1 时留下的笔误,
##     实际画的是 Cauchy 分位数.
jpeg("fig10.jpeg", height=800, width=800, quality = 100)
qqplot(QR, QM, main="", xlab="Rayleigh Quantiles", ylab="Sample Quantiles")
lines(QR, QR)
dev.off()


# NoteBook_20261214_Page27-28
## ===========================================================================
## 随机游走 Metropolis 方法 (Random Walk Metropolis, 讲义 1.4 节 Page 27-28)
##  ---------------------------------------------------------------------------
##  随机游走 Metropolis 抽样方法是 Metropolis 方法的一个特例:
##  * 候选点 Y 由一个对称的提议分布产生
##        g(Y | X_t) = g(|X_t - Y|);
##  * 每次迭代从 g(.) 生成一个随机增量 Z, 令
##        Y = X_t + Z;
##  * 例如, 随机增量 Z 可以从 N(0, sigma^2) 中产生, 此时
##        Y | X_t ~ N(X_t, sigma^2),  sigma > 0.
##  提议分布对称 => 接受率中提议密度相消 (q(Y|X_t)=q(X_t|Y)), 得到 Metropolis 接受率
##        alpha(X_t, Y) = f(Y) / f(X_t).
##
##  尺度参数 sigma 的选取 (讲义 Page 28):
##  * 随机游走 Metropolis 链的收敛性常常对尺度参数 sigma 的选取比较敏感;
##  * 当增量的方差太大时, 大部分候选点会被拒绝, 算法效率很低;
##  * 当增量的方差太小时, 候选点几乎都会被接受, 链就近似真正的随机游动
##    (相邻状态高度相关), 也是非常低效的;
##  * 一个实用准则是: 监督接受率, 它应该在 [0.15, 0.5] 的范围内.
##
##  下面以标准 Cauchy 为目标分布 (同例2), 对几个不同的 sigma 各跑一条长 10000 的链,
##  报告: 接受率 accept、平均跳步 mean|X_{t+1}-X_t|、变号频率、lag-1 自相关,
##  并检查接受率是否落在 [0.15, 0.5] 内 (不出图, 只看数值).
##  注: Cauchy 分布重尾, 极端大值会让普通样本自相关失真, 所以自相关对
##      atan(x) 计算: X ~ Cauchy(0,1) 时 atan(X) ~ U(-pi/2, pi/2) 有界.
## ===========================================================================

## 随机游走 Metropolis 抽样器: 目标标准 Cauchy, 增量 Z ~ N(0, sigma^2)
## 返回 list(x = 整条链, accept = 接受率)
rw_metropolis=function(sigma, m=10000, seed=111)
{
  f=function(x) 1/(pi*(1+x^2))        # 标准 Cauchy 密度 (同例2)
  set.seed(seed)                      # 固定种子, 结果可复现
  x=rep(0, m)                         # x[i] 存第 i 步的链状态
  x[1]=rnorm(1, mean=0, sd=sigma)     # 初值 x_1
  k=0                                 # 拒绝次数计数器
  u=runif(m)                          # 预生成 m 个 U(0,1)
  for (i in 2:m)
  {
    xt=x[i-1]                         # 当前状态 X_t
    z=rnorm(1, mean=0, sd=sigma)      # 随机增量 Z ~ N(0, sigma^2)
    y=xt+z                            # 候选点 Y = X_t + Z, 即 Y|X_t ~ N(X_t, sigma^2)
    if (u[i]<=f(y)/f(xt))             # 对称提议: alpha = f(Y)/f(X_t)
    {
      x[i]=y                          # 接受: 链移到候选点
    } else
    {
      x[i]=xt                         # 拒绝: 链原地不动, 重复上一个状态
      k=k+1                           # 拒绝次数加 1
    }
  }
  list(x=x, accept=1-k/m)
}

## ---- 不同尺度参数 sigma 的表现对比 (监督接受率) ----
sigmas=c(0.01, 0.1, 1, 10, 100)
cat("随机游走 Metropolis: 目标标准 Cauchy, 链长 m = 10000 (指标用后 60% 的链)\n")
cat(sprintf("%8s %8s %9s %9s %11s   %s\n",
            "sigma", "accept", "jump", "signchg", "acf1(atan)", "accept in [0.15,0.5] ?"))
for (sigma in sigmas)
{
  r=rw_metropolis(sigma)
  y=r$x[4001:10000]                   # 丢掉前 40% 预热期
  jump=mean(abs(diff(y)))             # 平均跳步: 每步链走多远
  signchg=mean(diff(sign(y))!=0)      # 变号频率: 跨越 0 的步数占比 (混合好则高)
  acf1=acf(atan(y), lag.max=1, plot=FALSE)$acf[2]   # atan 变换后的 lag-1 自相关
  ok=ifelse(r$accept>=0.15 && r$accept<=0.5, "是", "否")
  cat(sprintf("%8g %8.4f %9.4f %9.4f %11.4f   %s\n",
              sigma, r$accept, jump, signchg, acf1, ok))
}

## ---- 结果解读 (对照讲义 Page 28) ----
##  sigma = 0.01, 0.1: 接受率 0.998 / 0.975 (远超 0.5), 但平均跳步只有 0.008 / 0.076,
##    几乎不变号, acf = 0.999 —— 候选点几乎全被接受, 链近似真正的随机游动,
##    半天挪不动一步, 非常低效;
##  sigma = 100: 接受率只有 0.050 (< 0.15), 大部分候选点被拒绝, 链长期原地不动
##    (变号频率 0.021, acf = 0.897), 同样低效;
##  sigma = 10: 接受率 0.272 落在 [0.15, 0.5] 范围内, 跳步大 (1.20), acf 最小 (0.744)
##    —— 这正是例2 里 b = 10 的设置, 说明该步长选得合适;
##  所以可以用"监督接受率是否在 [0.15, 0.5]"来调节 sigma.

