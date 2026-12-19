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

