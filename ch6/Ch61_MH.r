## ===========================================================================

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch6/")

# NoteBook_20261214_Page7-11

## 例1: Metropolis-Hastings (MH) 方法 —— 从 Rayleigh 分布抽样
##  ---------------------------------------------------------------------------
##  目标分布: Rayleigh(sigma), 密度
##      f(x) = (x/sigma^2) * exp(-x^2/(2*sigma^2)),   x >= 0.
##  提议分布: y | x_t ~ chi-square(df = x_t), 即以 x_t 为自由度的卡方分布,
##      q(y | x_t) = dchisq(y, df = x_t).
##  提议分布不对称 (q(y|x_t) != q(x_t|y)), 必须用完整的 MH 接受率:
##      alpha(x_t, y) = [f(y) * q(x_t | y)] / [f(x_t) * q(y | x_t)],
##  其中 q(y|x_t) = dchisq(y, df = x_t) 是正向提议密度,
##       q(x_t|y) = dchisq(x_t, df = y) 是反向提议密度 (把 y 当当前状态).
##  更新规则: 抽 u ~ U(0,1); 若 u <= alpha 则接受候选 y (x_{t+1} = y),
##            否则拒绝, 链原地不动 (x_{t+1} = x_t, 即"重复旧值").
##  MH 定理保证: 这样构造的 Markov 链以 f 为平稳分布, 因此去掉预热期
##  (burn-in) 之后的链样本可以当作 Rayleigh(sigma) 的样本使用.
## ===========================================================================

## Rayleigh 密度函数 (支持向量化; 支撑为 x >= 0)
f=function(x, sigma) 
{
  stopifnot(sigma>0)                                  # 尺度参数必须为正
  if(any(x<0)) return(0)                              # x < 0 处密度为 0
  return((x/sigma^2)*exp(-x^2/(2*sigma^2)))
}

## ---- 初始化 ----
set.seed(111)               # 固定随机种子, 结果可复现
m=10000                     # 链长: 共生成 10000 个链状态
sigma=4                     # 目标分布 (Rayleigh) 的尺度参数
x=rep(0, m)                 # x[i] 用来存第 i 步的链状态
x[1]=rchisq(1, df=1)        # 初值 x_1: 任取一个正值, 这里取 chi-square(1) 的一次抽样
k=0                         # 计数器: 记录"拒绝"的次数
u=runif(m)                  # 一次性预生成 m 个 U(0,1), 供每步接受判定使用

## ---- MH 迭代: 从第 2 步到第 m 步 ----
for (i in 2:m) 
{
  xt=x[i-1]                             # 链的当前状态 x_t
  y=rchisq(1, df=xt)                    # 从提议分布 chi-square(df = x_t) 抽候选值 y

  ## 完整 MH 接受率 alpha = [f(y)*q(x_t|y)] / [f(x_t)*q(y|x_t)]
  num=f(y, sigma)*dchisq(xt, df=y)      # 分子: f(y) * q(x_t | y) (反向提议密度)
  den=f(xt, sigma)*dchisq(y, df=xt)     # 分母: f(x_t) * q(y | x_t) (正向提议密度)
  
  if (u[i]<=num/den)                    # u <= alpha 则接受 (alpha >= 1 时必然接受)
  {
    x[i]=y                              # 接受: 链移到候选值 y
  }
  else 
  {
    x[i]=xt                             # 拒绝: 链原地不动, 重复上一个状态
    k=k+1                               # 拒绝次数加 1
  }
}
print(k)                    # 拒绝总次数
print(k/m)                  # 拒绝率 (接受率 = 1 - k/m)

## ---- 轨迹图 (trace plot): 检查链是否收敛、混合得好不好 ----
## full chain: 全链 (含预热期) —— 看链从初值出发逐渐进入平稳状态的过程
index=1:m      
jpeg("fig1.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## burn-in: 丢掉前 20% 的预热期样本, 剩下的才是近似服从目标分布的样本
index=(0.2*m+1):m        
jpeg("fig2.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## tail: 只取最后 10%, 放大观察平稳段的局部波动 (有无粘滞、周期等)
index=(0.9*m+1):m       
jpeg("fig3.jpeg", height=1000, width=6000, quality = 100)
plot(index, x[index], type="l", main="", ylab="x")
dev.off()

## ---- 分位数比较 + QQ 图: 检验链样本是否服从 Rayleigh(sigma) ----
## Rayleigh 分布函数 F(x) = 1 - exp(-x^2/(2*sigma^2)),
## 令 F(x) = a 反解得理论分位数  F^{-1}(a) = sigma * sqrt(-2*log(1-a)).
## 丢掉 burn-in 后, 在 a = 0.005, 0.015, ..., 0.995 这些分位点上
## 对比样本分位数 QM 与理论分位数 QR: 两者越接近, 说明抽样越准.
## Rayleigh quantiles and QQ plot
index=(0.2*m+1):m                             
y=x[index]                                    # 去掉预热期后的链样本

a=seq(from=0.005, to=0.995, by=0.01)          # 分位点网格 (避开 0 和 1 两端)
QR=sigma*sqrt(-2*log(1-a))                    # Rayleigh 理论分位数
QM=quantile(y, a)                             # 样本分位数
print(cbind(QR, QM))                          # 两列并排对照

## 直方图 (密度刻度) + 理论密度曲线: 直观看整体形状是否吻合
jpeg("fig4.jpeg", height=800, width=800, quality = 100)
hist(y, breaks="scott", main="", xlab="", freq=FALSE)   # freq=FALSE: 纵轴为密度
lines(QR, f(QR, sigma=4))                               # 叠加理论密度 (此处的 4 即全局 sigma)
dev.off()

## QQ 图: 横轴为理论分位数 QR, 纵轴为样本分位数 QM;
## 若样本确实来自 Rayleigh(sigma), 点应大致落在参考线 y = x 上
jpeg("fig5.jpeg", height=800, width=800, quality = 100)
qqplot(QR, QM, main="", xlab="Rayleigh Quantiles", ylab="Sample Quantiles")
lines(QR, QR)                                           # 参考线 y = x
dev.off()

