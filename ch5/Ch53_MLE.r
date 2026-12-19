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

#NoteBook_20261123_Page26

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch5/")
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



# NoteBook_20261123_Page32 function_uniroot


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


# NoteBook_20261130_Page1-8 Newton-MLE
## ===========================================================================
## (3) Newton 法求 MLE (讲义 3.3 节 + 例7: Cauchy 分布的位置参数)
##  ---------------------------------------------------------------------------
##  讲义思路: MLE 是解最优化问题 theta_hat = argmax_{theta in Θ} l(theta),
##  它可以转化为求解得分方程 (score equation)
##        grad l(theta) = 0.
##  于是可以把 Ch51_Root.r 里的 Newton 法搬过来, 只是把求根的函数换成 grad l:
##        theta^(t+1) = theta^(t) - [grad^2 l(theta^(t))]^(-1) * grad l(theta^(t))
##                    = theta^(t) + [H(theta^(t))]^(-1) * U(theta^(t))
##  其中
##        U(theta) = grad l(theta)        梯度, p×1 向量
##        H(theta) = -grad^2 l(theta)     观测 Hessian 矩阵, p×p (极大值附近正定)
##  两个迭代式是一回事: 用 grad^2 l 时前面是 "-", 用 H 时前面是 "+".
##  p = 1(单个参数)时矩阵求逆退化为除以二阶导数 l''(mu).
##
##  讲义给出的步骤:
##    Step0: 从位置参数 mu=2, 尺度参数 1 的 Cauchy 分布生成 n = 200 的观测数据;
##    Step1: 选取初值 mu^(0), 设置容忍精度 eps = 1e-4, 最大迭代次数 200;
##    Step2: mu^(t+1) = mu^(t) - l'(mu^(t)) / l''(mu^(t));
##    Step3: 重复 Step2, 直到 |mu^(t+1) - mu^(t)| < eps.
##
##  例7: Cauchy(位置 mu, 尺度 1), 密度 p(x,mu) = 1 / (pi*(1+(x-mu)^2))
##    对数似然   l(mu)   = -n*log(pi) - sum log(1 + (x_i-mu)^2)
##    一阶导     l'(mu)  = sum 2(x_i-mu) / (1+(x_i-mu)^2)          <- 得分函数
##    二阶导     l''(mu) = sum 2((x_i-mu)^2 - 1) / (1+(x_i-mu)^2)^2
## ===========================================================================
set.seed(20261130)
n=200
mu.true=2
x=rcauchy(n, location=mu.true, scale=1)      # Step0: 生成观测数据

## 对数似然 l(mu)
logL=function(mu, x)
{
  -length(x)*log(pi)-sum(log(1+(x-mu)^2))
}

## 一阶导 l'(mu) (得分函数)
dlogL=function(mu, x)
{
  sum(2*(x-mu)/(1+(x-mu)^2))
}

## 二阶导 l''(mu)
d2logL=function(mu, x)
{
  sum(2*((x-mu)^2-1)/(1+(x-mu)^2)^2)
}

## Step1: 初值. Cauchy 分布重尾, 样本均值会被个别极端值带跑;
##        样本中位数对 Cauchy 分布是稳健且相合的估计, 取 mu^(0) = median(x)
mu0=median(x)
eps=1e-4
iter.max=200

## Step2 & Step3: Newton 迭代, 相邻两步之差 < eps 时停止
mu.cur=mu0
mu.old=mu0-1             # 同 Ch51_Root.r 里 nt() 的技巧: 制造初值差, 保证进入循环
it=0
while(it<iter.max & abs(mu.cur-mu.old)>eps)
{
  it=it+1
  mu.old=mu.cur                                   # 上一轮的近似
  mu.cur=mu.old-dlogL(mu.old, x)/d2logL(mu.old, x)   # Newton 更新
  cat(it, c(mu.old, mu.cur, abs(mu.cur-mu.old)), "\n")   # (旧值, 新值, 步长)
}
mu.hat=mu.cur

cat("\nNewton 法求得的 MLE: mu_hat =", mu.hat, "  (迭代", it, "次)\n")
cat("真值 mu =", mu.true, "   样本中位数 =", median(x), "\n")

## 对照1: 得分方程 l'(mu) = 0 也可以直接用 Ch51_Root.r 的 uniroot() 来解
##        (MLE 附近 l'(mu) 单调递减, 区间 [0, 4] 两端变号)
out=uniroot(dlogL, lower=0, upper=4, x=x)
cat("uniroot 解得分方程: mu =", out$root, "\n")

## 对照2: 不推导数, 直接把 -l(mu) 交给 optim() 做数值优化
fit=optim(par=mu0, fn=function(m) -logL(m, x), method="BFGS")
cat("optim(BFGS) 的 MLE: mu =", fit$par, "\n")
## 三种做法(Newton / uniroot / optim)给出的 mu_hat 一致, 且都接近真值 2.



## ===========================================================================
## (4) 思考2: 两参数 Cauchy 分布的 MLE (位置 mu 和尺度 gamma 都要估计)
##  ---------------------------------------------------------------------------
##  密度 f(x; mu, gamma) = 1 / [pi*gamma*(1+((x-mu)/gamma)^2)]
##                       = gamma / [pi*(gamma^2 + (x-mu)^2)],  x ∈ R
##  参数向量 theta = (mu, gamma)' (2×1)
##  对数似然 l(theta) = n*log(gamma) - n*log(pi) - sum log(gamma^2 + (x_i-mu)^2)
##  梯度 grad l(theta) = ( dl/dmu , dl/dgamma )'  (2×1)
##  二阶导矩阵 grad^2 l(theta) = [ d2l/dmu2      d2l/dmu dgamma ;
##                                 d2l/dgamma dmu  d2l/dgamma2  ]  (2×2)
##  迭代: theta^(t+1) = theta^(t) - [grad^2 l(theta^(t))]^(-1) * grad l(theta^(t))
##        二维时用 solve(A, b) 直接求出 A^(-1) b, 不用显式求逆.
##  说明: 下面的样本 x 本来就是从 Cauchy(mu=2, gamma=1) 生成的,
##        所以真值 (mu, gamma) = (2, 1) 可作为参照.
## ===========================================================================
logL2=function(theta, x)
{
  mu=theta[1]; gam=theta[2]
  length(x)*log(gam)-length(x)*log(pi)-sum(log(gam^2+(x-mu)^2))
}

## 梯度: (dl/dmu, dl/dgamma)'
dlogL2=function(theta, x)
{
  mu=theta[1]; gam=theta[2]
  u=x-mu; den=gam^2+u^2
  c(sum(2*u/den),                       # dl/dmu
    length(x)/gam-sum(2*gam/den))       # dl/dgamma
}

## 二阶导矩阵 (2×2): [d2l/dmu2, d2l/dmu dgamma; d2l/dgamma dmu, d2l/dgamma2]
d2logL2=function(theta, x)
{
  mu=theta[1]; gam=theta[2]
  u=x-mu; den=gam^2+u^2
  dmu2=sum(2*(u^2-gam^2)/den^2)                 # d2l/dmu2
  dgam2=-length(x)/gam^2-sum(2*(u^2-gam^2)/den^2)   # d2l/dgamma2
  dmugam=sum(-4*gam*u/den^2)                    # d2l/dmu dgamma (对称)
  matrix(c(dmu2, dmugam, dmugam, dgam2), 2, 2)
}

## 初值: mu 用样本中位数; gamma 用 mad(x, constant=1)
## (对 Cauchy 分布, 未乘 1.4826 的 MAD 依概率收敛到 gamma, 因为
##  P(|X-mu| <= gamma) = 1/2; mad() 默认乘 1.4826 是正态一致性因子)
theta0=c(median(x), mad(x, constant=1))
eps=1e-4
iter.max=200

theta.cur=theta0
theta.old=theta0+c(1, 1)          # 制造初值差, 保证进入循环
it=0
while(it<iter.max & sqrt(sum((theta.cur-theta.old)^2))>eps)   # ||theta^(t+1)-theta^(t)|| < eps
{
  it=it+1
  theta.old=theta.cur
  theta.cur=theta.old-solve(d2logL2(theta.old, x), dlogL2(theta.old, x))
  cat(it, c(theta.cur, sqrt(sum((theta.cur-theta.old)^2))), "\n")  # (mu, gamma, 步长)
}
theta.hat=theta.cur

cat("\nNewton 法求得的 MLE: mu_hat =", theta.hat[1], " gamma_hat =", theta.hat[2],
    "  (迭代", it, "次)\n")

## 对照: 把 -l(theta) 交给 optim() 做数值优化; gamma 必须为正, 用 L-BFGS-B 加下界
fit2=optim(par=theta0, fn=function(th) -logL2(th, x),
           method="L-BFGS-B", lower=c(-Inf, 1e-8))
cat("optim(L-BFGS-B) 对照: mu =", fit2$par[1], " gamma =", fit2$par[2], "\n")

## 讲义第 8 页的讨论: 迭代式 theta^(t+1) = theta^(t) + [H(theta^(t))]^(-1) U(theta^(t))
## 里每步要做 p×p 矩阵 H 的求逆(或解线性方程组), p 大时开销大, 而且 H 未必处处正定.
## 三种常见的替代:
##   (1) 拟 Newton 法 (quasi-Newton): 用 H* 近似 H, 例如 BFGS 只做秩一/秩二更新;
##   (2) MM 算法: 构造替代(surrogate)函数, 用替代函数的曲率代替 H;
##   (3) 带步长 alpha 的 Newton 法(阻尼 Newton): theta^(t+1) = theta^(t) + alpha*[H]^(-1)*U,
##       步长 alpha 用一维搜索/下山法来选, 保证对数似然确实增大.
