###############################################################################
##  极大似然估计 (Maximum likelihood estimation)
##  ---------------------------------------------------------------------------
##  记样本 x_1,...,x_n 的联合密度为 L(theta) = prod f(x_i; theta),
##  对数似然 l(theta) = sum log f(x_i; theta), 则 MLE 为
##        theta_hat = argmax l(theta)  <=>  argmin (-l(theta)).
##
##  R 的 stats4::mle() 是一个"通用数值优化器"(内部调用 optim),
##  它要求输入 负对数似然函数 (-l), 而不是 l 本身,
##  因为 optim 默认做"最小化".
##
##  mle(minuslogl, start = list(...))
##    minuslogl: 负对数似然函数
##    start    : 参数初值的 named list; 若函数的形参带默认值, 可省略 start
##  返回 S4 对象, 用 summary() / coef() / confint() / logLik() 等提取结果.
##
##  本脚本内容:
##    (1) 指数分布 Exp(theta) 的 MLE, 演示 mle() 的三种初值写法
##    (2) Gamma 分布 (r, lambda) 的 MLE, 用形状参数已"消去"的剖面似然 + uniroot,
##        并用 20000 次蒙特卡洛模拟考察 MLE 的抽样分布与偏差
###############################################################################


## ===========================================================================
## (1) 指数分布 Exp(theta): 只用 mle() 演示
##     密度 f(y) = theta * exp(-theta*y), y > 0
##     对数似然 l(theta) = n*log(theta) - theta*sum(y)
##     求导 n/theta - sum(y) = 0  =>  theta_hat = n / sum(y) = 1 / mean(y)
## ===========================================================================
set.seed(999)
y=rexp(50, rate=2)                # 真值 theta = 2, n = 50
## 负对数似然: 注意形参 theta=1 的默认值就是初值!
## 有了默认值, 调用 mle(mlogL) 时就不必再给 start.
mlogL=function(theta=1)
{
 return(-(length(y)*log(theta)-theta*sum(y)))
}

library(stats4)                   # mle() 在这个包里
fit1=mle(mlogL)                   # 初值取形参默认值 theta = 1
summary(fit1)                     # 输出 Estimate / Std. Error / AIC

fit2=mle(mlogL, start=list(theta=1))            # 显式给初值 1, 与 fit1 等价
summary(fit2)

fit3=mle(mlogL, start=list(theta=1/mean(y)))    # 用矩估计 1/ybar 做初值
summary(fit3)
## 三种初值给出几乎相同的估计, 因为指数分布的对数似然是严格凹的,
## 从任何正初值出发都会收敛到唯一的极大值点 1/ybar.
## (若似然是多峰的, 不同初值可能收敛到不同局部极大, 那时初值就很重要了.)


## ===========================================================================
## (2) Gamma 分布 Gamma(r, lambda) 的 MLE (两个参数都要估)
##  ---------------------------------------------------------------------------
##  密度   f(x) = lambda^r / Gamma(r) * x^{r-1} * exp(-lambda x)
##  对数似然 l(r,lambda)
##      = n*r*log(lambda) - n*log(Gamma(r)) + (r-1)*sum log x - lambda*sum x
##
##  对 lambda 求导:  n*r/lambda - sum x = 0   =>  r = lambda * xbar
##  对 r 求导:       n*log(lambda) - n*psi(r) + sum log x = 0
##                   (psi = digamma = Gamma'/Gamma)
##
##  把 r = lambda*xbar 代入第二个方程, 得到只含 lambda 的一元方程
##  (这就是"剖面似然"的思想: 先解出一个参数的显式表达式, 再代回):
##        psi(lambda*xbar) - mean(log x) - log(lambda) = 0
##  用 uniroot() 解出 lambda_hat, 再由 r_hat = lambda_hat * xbar 得到 r_hat.
## ===========================================================================
m=20000                           # 蒙特卡洛重复次数
n=200                             # 每次模拟的样本量
r=5                               # 真实形状参数
lambda=2                          # 真实率参数

## 剖面似然方程 psi(lambda*xbar) - mean(log x) - log(lambda) = 0
## 注意: 形参名 lambda 与全局的 lambda 同名, uniroot 会优先用传入的 lambda
obj=function(lambda, x)
{
 digamma(lambda*mean(x))-mean(log(x))-log(lambda)
}

est=matrix(0, m, 2)               # 每行存一次模拟的 (r_hat, lambda_hat)
for (i in 1:m)
{
  x=rgamma(n, shape=r, rate=lambda)          # 生成 Gamma(5, 2) 样本
  ## uniroot(函数, 区间, 其他实参): 把 x 作为附加参数传给 obj
  ## 区间取 (0.001, 1e6), 保证端点处方程变号
  u=uniroot(obj, lower=.001, upper=10e5, x=x)
  lambda.hat=u$root                          # 数值解
  r.hat=mean(x)*lambda.hat                   # 由关系式 r = lambda*xbar 反解
  est[i, ]=c(r.hat, lambda.hat)
}

## 20000 次估计的均值, 用来考察 MLE 的偏差
## (真值: r = 5, lambda = 2)
ML=apply(est, 2, mean)
print(ML)

## 画 r_hat 的抽样分布: 黑点标出 20000 次的均值
jpeg("fig2.jpeg", height=1000, width=1000, quality = 100)
hist(est[, 1], breaks="scott", freq=FALSE, xlab="r", main="")
points(ML[1], 0, cex=1.5, pch=20)      # 在 y=0 处标出均值位置
dev.off()

## 画 lambda_hat 的抽样分布
jpeg("fig3.jpeg", height=1000, width=1000, quality = 100)
hist(est[, 2], breaks="scott", freq=FALSE, xlab=bquote(lambda), main="")
points(ML[2], 0, cex=1.5, pch=20)
dev.off()

## 观察要点:
##  1) 两个直方图都接近钟形(仅有轻微右偏), 说明 n = 200 时 MLE 已近似正态
##     —— 这正是 MLE 的"渐近正态性"; 若把 n 改小(如 n = 20),
##     偏态与偏差都会明显得多;
##  2) 本次运行 ML ≈ (5.08, 2.03), 与真值 (5, 2) 很接近, 但都略偏大,
##     说明这两个 MLE 存在轻微的正偏差. MLE 一般不是无偏估计,
##     但偏差随 n 增大而趋于 0(相合性);
##  3) breaks="scott" 按 Scott 规则自动确定组宽 h = 3.5*sd*n^(-1/3);
##     freq=FALSE 表示纵轴为密度(总面积为 1), 便于与理论密度曲线对照;
##  4) points(x, 0, ...) 是在 y = 0 处画一个点, 用来标出 20000 次估计的均值位置.
