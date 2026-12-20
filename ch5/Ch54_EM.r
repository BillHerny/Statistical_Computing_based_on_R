#NoteBook_20261130_Page9

###############################################################################
##  EM 算法 (Expectation-Maximization)
##  ---------------------------------------------------------------------------
##  适用场景: 观测数据 Y 的似然很难直接最大化, 但若引入"缺失数据/潜变量" Z,
##            完全数据 (Y, Z) 的似然很容易最大化(常常有显式解).
##
##  两个交替的步骤 (从 theta^{(t)} 出发):
##    E 步: 求完全数据对数似然的条件期望
##            Q(theta | theta^{(t)}) = E[ log p(Y,Z;theta) | Y, theta^{(t)} ]
##            —— 只需算出 Z 的"充分统计量"的条件期望(相当于把缺失部分补上)
##    M 步: 最大化 Q
##            theta^{(t+1)} = argmax_theta Q(theta | theta^{(t)})
##
##  重要性质: 每步都保证观测数据的对数似然不下降,
##            L(theta^{(t+1)}) >= L(theta^{(t)}),
##            因此只要 L 有上界, 算法一定收敛到稳定点(通常是局部极大).
##
##  收敛准则: |theta^{(t+1)} - theta^{(t)}| < epsilon, 或 |L 的变化| < epsilon,
##            并设 max.iter 防止死循环.
##
##  本脚本两个例子:
##    (1) 多项分布(有一个类别被合并, 需要"拆分")—— 演示 E 步如何按比例分摊
##    (2) 正态分布(部分数据缺失)        —— 演示 E 步如何补上矩
###############################################################################


# Note: 20261130_Page18
setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch5/")
## ===========================================================================
## (1) 多项分布参数的 EM 算法
##  ---------------------------------------------------------------------------
##  数据: 三类计数 x1 = 55, x2 = 18, x34 = 127 (后两类被合并在一起, 总 n = 200).
##  只观测到 "第 3 类与第 4 类之和" x34, 需要把它拆成 x3 与 x4,
##  拆分比例取决于未知参数 theta.
##
##  E 步: 给定当前的 theta^(t), 把合并计数 x34 按比例分给第 3 类
##          x3^(t) = x34 * theta / (theta + 2)
##        (两个类别的概率之比为 theta : 2, 所以占比是 theta/(theta+2))
##  M 步: 有了"完整数据" (x1, x2, x3) 之后, theta 的更新就是二项分布的 MLE
##          theta^(t+1) = (x2 + x3^(t)) / (x1 + x2 + x3^(t))
##        —— 分子是"成功"的总数, 分母是参与该二项分布的总观测数.
##
##  为什么这样迭代会收敛:
##    把 x3^(t) 的表达式代入更新式, 迭代是 theta <- g(theta) 的形式,
##    在不动点 theta* 处有
##        theta* = (x2 + x34*theta*/(theta*+2)) / (x1 + x2 + x34*theta*/(theta*+2))
##    两边同乘 (x1+x2)(theta*+2) + x34*theta*^2 = ... 整理后得到
##        200*theta*^2 + theta* - 36 = 0
##    取正根 theta* = (-1 + sqrt(28801))/400 ≈ 0.4218
##    (这正是该例 EM 算法的不动点, 也等于观测数据似然的极大值点.)
###############################################################################
x1 = 55                           # 第 1 类计数(已观测)
x2 = 18                           # 第 2 类计数(已观测)
x34 = 127                         # 第 3、4 类合并后的计数(只知道总和)

max.iter = 100                    # 最大迭代次数, 防止死循环
epsilon = 1e-8                    # 收敛精度
htheta = NULL                     # 存放迭代序列 theta^(0), theta^(1), ...
htheta[1] = 0                     # 初值 theta^(0) = 0

for (t in 1:max.iter)
{
  ## E 步: 把 x34 按比例 theta/(theta+2) 分给第 3 类
  hx3 = x34*htheta[t]/(htheta[t]+2)

  ## M 步: 用"补全后"的 x3 更新 theta
  ## (分子 = 第 2 类 + 第 3 类, 分母 = 该二项分布对应的总观测数)
  htheta[t+1] = (x2+hx3)/(x1+x2+hx3)

  ## 收敛判断: 参数变化小于 epsilon 就停
  if (abs(htheta[t+1]-htheta[t])<epsilon) break
}
print(htheta)                     # 打印整条迭代序列(可见前几步变化很大, 之后迅速稳定)

## 理论不动点(见上方注释的推导), 可用于核对数值结果:
cat("theoretical fixed point theta* =",
    (-1+sqrt(1+4*200*36))/(2*200), "\n")



# Note: 20261207_Page1---Page5

## ===========================================================================
## (2) 正态分布参数的 EM 算法 (数据缺失情形)
##  ---------------------------------------------------------------------------
##  设定: n = 1000 个观测, 但只观测到前 m = 600 个, 后 400 个缺失.
##  记观测部分 x_1..x_m, 缺失部分 x_{m+1}..x_n.
##
##  E 步: 用当前参数 (mu_t, sigma2_t) 的条件期望补上缺失部分
##          E[x_i] = mu_t,  E[x_i^2] = mu_t^2 + sigma2_t   (i > m)
##        因而完全数据的充分统计量变为
##          s1 = sum_{obs} x + (n-m)*mu_t
##          s2 = sum_{obs} x^2 + (n-m)*(mu_t^2 + sigma2_t)
##  M 步: 正态(MLE 形式)的更新
##          mu_{t+1}     = s1 / n
##          sigma2_{t+1} = s2 / n - mu_{t+1}^2
##
##  不动点: 令 mu = mu_t = mu_{t+1}, 得 mu* = mean(观测部分);
##          同理 sigma2* = (观测部分的二阶中心矩),
##          与"只对观测数据做正态 MLE"完全一致, 说明 EM 求出了正确的 MLE.
## ===========================================================================
## 生成数据
set.seed(1)                       # 固定随机种子, 结果可重复
n = 1000
x = rnorm(n, mean = 2, sd = 2)    # 真实参数 mu = 2, sigma = 2

m = 600                           # 实际"观测到"的个数
## 只把前 m 个当作观测数据, 预先算好它们的充分统计量
sx  = sum(x[1:m])                 # sum x_i
sx2 = sum(x[1:m]^2)               # sum x_i^2

max.iter = 100
epsilon = 1e-8
hmu      = rep(0, max.iter)       # 存放 mu 的迭代序列
hsigma2  = rep(0, max.iter)       # 存放 sigma^2 的迭代序列
hmu[1]     = 0                    # 初值
hsigma2[1] = 1

for (t in 1:max.iter)
{
  ## E 步: 把 400 个缺失观测用当前参数"补上"
  s1 = sx+(n - m)*hmu[t]                       # 一阶矩: 缺失部分补 mu
  s2 = sx2+(n - m)*(hmu[t]^2+hsigma2[t])       # 二阶矩: 缺失部分补 mu^2 + sigma^2

  ## M 步: 用补全后的充分统计量更新参数
  hmu[t+1] = s1/n
  hsigma2[t+1] = s2/n-hmu[t+1]^2               # 二阶矩 - 一阶矩的平方 = 方差

  ## 两个参数都稳定了才停
  if(abs(hmu[t+1]-hmu[t])<epsilon
     && abs(hsigma2[t+1]-hsigma2[t])<epsilon) break
}
print(hmu)                        # 注意: 打印的是整个长度 100 的向量, 后面全是重复值
print(hsigma2)

## 核对: EM 的极限应等于"只用观测部分"的 MLE
cat("EM    : mu =", hmu[t+1], " sigma2 =", hsigma2[t+1], "\n")
cat("直接算: mu =", mean(x[1:m]), " sigma2 =", mean((x[1:m]-mean(x[1:m]))^2), "\n")



# Note: 20261207_Page14_ MVN的EM
## ===========================================================================
## (3) 正态混合模型的 EM 算法 (讲义 4.4 节 Page 8-13 + 例11 Page 13)
##  ---------------------------------------------------------------------------
##  模型 (k = 2 个分量, 公共方差):
##      f(x; theta) = p_1 * N(mu_1, sigma^2) + p_2 * N(mu_2, sigma^2),
##      p_1 = p, p_2 = 1-p,   theta = (p, mu_1, mu_2, sigma^2).
##  注意: 混合模型"标签不可识别" (讲义 Page 8-9):
##      (p_1, mu_1, mu_2, sigma^2) 与 (p_2, mu_2, mu_1, sigma^2) 给出同一个密度.
##
##  引入潜变量 (讲义 Page 10)
##      z_ij = 1{ 第 j 个观测 x_j 来自第 i 个分量 },  i = 1,2; j = 1,...,n,
##  完全数据的对数似然为
##      l(y; theta) = sum_i sum_j z_ij log p_i
##                    - (1/2) sum_i sum_j z_ij (log sigma^2 + (x_j-mu_i)^2/sigma^2)
##                    + const.
##
##  E 步 (讲义 Page 11): 给定 theta^(t-1), 由 Bayes 定理算 z_ij 的条件期望
##      z_ij^(t-1) = E(z_ij | x, theta^(t-1))
##                 = p_i^(t-1) f_i(x_j; theta^(t-1))
##                   / sum_l p_l^(t-1) f_l(x_j; theta^(t-1))
##    (两分量时算出 z_1j 后, z_2j = 1 - z_1j)
##
##  M 步 (讲义 Page 12): 最大化 Q 得显式更新
##      p_i^(t)    = (1/n) sum_j z_ij^(t-1)
##      mu_i^(t)   = sum_j z_ij^(t-1) x_j / sum_j z_ij^(t-1)
##      sigma2^(t) = (1/n) sum_i sum_j z_ij^(t-1) (x_j - mu_i^(t))^2
##
##  例11 (Page 13): z = (x1,...,xn)^T 来自混合正态分布
##      p*N(mu_1, sigma^2) + (1-p)*N(mu_2, sigma^2),
##  按讲义手写标注取真值 p = 0.6, mu_1 = 1, mu_2 = 4, sigma^2 = 1, eps = 1e-4;
##  通过 EM 算法给出参数 p, mu_1, mu_2, sigma^2 的估计.
##  (讲义"思考": ① 生成混合正态分布数据 (set.seed); ② 对 theta 做 EM 估计)
## ===========================================================================

## EM 函数: 两分量正态混合 (公共方差) 的 EM 算法
##   x      : 观测数据
##   theta0 : 初值 (p, mu1, mu2, sigma2)
##   epsilon: 收敛精度 (相邻两次迭代参数的最大变化 < epsilon 即停)
## 返回 list(theta=估计, iter=迭代次数, hist=迭代轨迹, loglik=对数似然轨迹)
em_mix=function(x, theta0, epsilon=1e-4, max.iter=1000)
{
  n=length(x)
  theta=theta0
  hist=matrix(0, nrow=max.iter+1, ncol=4)  # 第 t+1 行存 theta^(t)
  hist[1, ]=theta
  ll=function(th)                          # 观测数据的对数似然
  {
    p=th[1]; mu1=th[2]; mu2=th[3]; s2=th[4]
    sum(log(p*dnorm(x, mu1, sqrt(s2))+(1-p)*dnorm(x, mu2, sqrt(s2))))
  }
  loglik=numeric(max.iter+1)               # 每步的对数似然 (用于验证 EM 单调不降)
  loglik[1]=ll(theta)

  for (t in 1:max.iter)
  {
    p=theta[1]; mu1=theta[2]; mu2=theta[3]; s2=theta[4]

    ## ---- E 步: 责任度 z_ij^(t-1) = E(z_ij | x, theta^(t-1)) ----
    d1=p*dnorm(x, mu1, sqrt(s2))           # p_1^(t-1) f_1(x_j; theta^(t-1))
    d2=(1-p)*dnorm(x, mu2, sqrt(s2))       # p_2^(t-1) f_2(x_j; theta^(t-1))
    z1=d1/(d1+d2)                          # z_1j^(t-1): 第 j 个观测来自分量 1 的后验概率
    z2=1-z1                                # z_2j^(t-1)

    ## ---- M 步: 最大化 Q(theta | theta^(t-1)) 的显式更新 ----
    p.new=mean(z1)                         # p_1^(t) = (1/n) sum_j z_1j  (p_2^(t) = 1 - p_1^(t))
    mu1.new=sum(z1*x)/sum(z1)              # mu_1^(t) = sum z_1j x_j / sum z_1j
    mu2.new=sum(z2*x)/sum(z2)              # mu_2^(t) = sum z_2j x_j / sum z_2j
    s2.new=(sum(z1*(x-mu1.new)^2)+sum(z2*(x-mu2.new)^2))/n   # sigma2^(t)

    theta.new=c(p.new, mu1.new, mu2.new, s2.new)
    hist[t+1, ]=theta.new
    loglik[t+1]=ll(theta.new)

    ## ---- 收敛判断: 四个参数的变化都 < epsilon ----
    if (max(abs(theta.new-theta))<epsilon) { theta=theta.new; break }
    theta=theta.new
  }
  list(theta=theta, iter=t, hist=hist[1:(t+1), , drop=FALSE], loglik=loglik[1:(t+1)])
}

## ---- 例11 的数据: 从混合正态生成 (讲义"思考①": 用 set.seed 固定种子) ----
set.seed(20261207)
n=1000                          # 样本量 (讲义未指定, 取与例10 相同的 n = 1000)
p.true=0.6                      # 真值 (讲义手写标注)
mu.true=c(1, 4)
sigma2.true=1
## 先按概率 (0.6, 0.4) 抽每个观测的分量标签, 再从对应 N(mu_i, sigma^2) 生成观测
comp=sample(1:2, size=n, replace=TRUE, prob=c(p.true, 1-p.true))
x=rnorm(n, mu.true[comp], sqrt(sigma2.true))

## ---- 例11: 用 EM 算法估计 theta = (p, mu_1, mu_2, sigma^2) ----
## 初值任取, 这里 theta^(0) = (0.5, 0, 5, 1); 收敛精度 eps = 1e-4 (讲义标注)
fit1=em_mix(x, theta0=c(0.5, 0, 5, 1), epsilon=1e-4, max.iter=1000)
est=fit1$theta
names(est)=c("p","mu1","mu2","sigma2")
cat("例11 EM 估计:\n")
print(round(est, 4))
cat("迭代次数 =", fit1$iter, "\n")
cat("真值: p =", p.true, " mu1 =", mu.true[1], " mu2 =", mu.true[2],
    " sigma2 =", sigma2.true, "\n")
cat("对数似然: 初值", round(fit1$loglik[1], 3), "-> 收敛", round(tail(fit1$loglik, 1), 3),
    "; 单调不降:", all(diff(fit1$loglik)>=-1e-8), "\n")

## 迭代轨迹 (第 0~5 步 + 最后一步)
show.idx=unique(c(1:min(6, fit1$iter+1), fit1$iter+1))
traj=round(fit1$hist[show.idx, ], 4)
colnames(traj)=c("p","mu1","mu2","sigma2")
rownames(traj)=paste0("t=", show.idx-1)
print(traj)

## ---- 标签不可识别 (讲义 Page 8-9): 把初值 mu1, mu2 对调 ----
## EM 会收敛到"标签互换"的等价解 (p,mu1,mu2) -> (1-p,mu2,mu1), sigma2 不变,
## 混合密度完全一样; 实践中按 mu1 < mu2 给分量编号即可消除歧义.
fit2=em_mix(x, theta0=c(0.5, 5, 0, 1), epsilon=1e-4)
cat("\n初值 (mu1, mu2) 对调后: theta =", round(fit2$theta, 4),
    " (迭代", fit2$iter, "次)\n")

## ---- 直方图 + EM 拟合的混合密度 (直观检查) ----
jpeg("fig_em_mix.jpeg", height=800, width=1200, quality = 100)
hist(x, breaks="scott", freq=FALSE, main="", xlab="x")
z=seq(min(x), max(x), length=200)
lines(z, est[1]*dnorm(z, est[2], sqrt(est[4]))
         +(1-est[1])*dnorm(z, est[3], sqrt(est[4])), col="red", lwd=2)
dev.off()



## ===========================================================================
## (4) EM 估计量的方差: Bootstrap 方法 (讲义 4.5 节 Page 14)
##  ---------------------------------------------------------------------------
##  讲义给出的算法:
##    Step1: 用观测数据 x_1,...,x_n 和 EM 算法得到一个估计 theta_hat;
##    Step2: 有放回地从观测数据中抽出 Bootstrap 样本 (x_1*,...,x_n*),
##           对它应用 EM 算法得到估计 theta_hat^(b), b = 1,...,B;
##    Step3: 用 theta_hat^(1),...,theta_hat^(B) 的样本协方差矩阵,
##           作为 theta_hat 的协方差矩阵的估计 (对角元开方即标准误).
##  实现要点:
##    * 直接用第(3)节例11 的数据与估计 theta_hat = est 作为 Step1;
##    * 每个 Bootstrap 样本的 EM 以 theta_hat 作初值: 收敛快, 也不会标签互换;
##    * 目标参数 theta = (p, mu1, mu2, sigma2), Bootstrap 次数 B = 200.
## ===========================================================================
B=200                             # Bootstrap 重复次数
set.seed(20261207)                # 固定种子, Bootstrap 结果可复现
boot=matrix(0, nrow=B, ncol=4)    # 第 b 行存第 b 个 Bootstrap 样本的 EM 估计
boot.iter=numeric(B)              # 记录每个 Bootstrap 样本的 EM 迭代次数
for (b in 1:B)
{
  ## Step2: 有放回抽样得到 Bootstrap 样本, 再跑一次 EM
  idx=sample(1:n, size=n, replace=TRUE)
  fb=em_mix(x[idx], theta0=est, epsilon=1e-4, max.iter=1000)
  boot[b, ]=fb$theta
  boot.iter[b]=fb$iter
}
colnames(boot)=c("p","mu1","mu2","sigma2")

## Step3: Bootstrap 样本协方差矩阵 -> 协方差矩阵 / 标准误的估计
cov.boot=cov(boot)                # 4×4 协方差矩阵估计
se.boot=sqrt(diag(cov.boot))      # 各参数标准误 = 对角线开方
names(se.boot)=c("p","mu1","mu2","sigma2")

cat("\nBootstrap 协方差矩阵估计 (B =", B, "):\n")
print(round(cov.boot, 6))
cat("Bootstrap 标准误:\n")
print(round(se.boot, 4))
cat("每个 Bootstrap 样本的 EM 迭代次数: 平均", round(mean(boot.iter), 1),
    ", 最多", max(boot.iter), "\n")

## 用 Bootstrap 标准误构造近似 95% 置信区间: theta_hat ± 1.96*se
ci=cbind(lower=est-1.96*se.boot, upper=est+1.96*se.boot)
print(round(ci, 4))


## ===========================================================================
## 结果小结 (种子固定, 可复现)
##  ---------------------------------------------------------------------------
##  * 例11: EM 从 theta^(0) = (0.5, 0, 5, 1) 出发, 13 次迭代收敛到
##        p_hat = 0.5772, mu1_hat = 0.9765, mu2_hat = 3.9282, sigma2_hat = 0.9991,
##    与真值 (0.6, 1, 4, 1) 接近; 观测对数似然从 -2433.274 单调上升到 -1930.265
##    (验证了 EM "每步不降低观测似然" 的性质).
##  * 把 (mu1, mu2) 的初值对调后, EM 收敛到 (0.4228, 3.9282, 0.9765, 0.9991),
##    恰为 (1-p_hat, mu2_hat, mu1_hat, sigma2_hat): 只是标签互换, 混合密度不变
##    —— 混合模型"标签不可识别"的直观展示.
##  * Bootstrap (B = 200) 给出的标准误:
##        se(p) = 0.0194, se(mu1) = 0.0567, se(mu2) = 0.0710, se(sigma2) = 0.0627;
##    Bootstrap 估计的均值与 theta_hat 很接近, 说明 theta_hat 的抽样波动
##    可以用 Bootstrap 协方差矩阵来刻画 (讲义 4.5 节的做法).
## ===========================================================================