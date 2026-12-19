#Notebook_20261116_Page21

###############################################################################
##  Bootstrap 置信区间 (Bootstrap confidence intervals)
##  ---------------------------------------------------------------------------
##  记 theta_hat 为点估计, theta_hat^*(1..B) 为 B 个 bootstrap 重复,
##     se_B     = sd(theta_hat^*)
##     z_{1-a/2}= qnorm(1 - alpha/2), 如 95% 时为 1.96
##
##  三种基本区间 (alpha 为显著性水平):
##   1) 标准正态 (Normal):
##        [ theta_hat - z_{1-a/2}*se_B ,  theta_hat + z_{1-a/2}*se_B ]
##      假设 theta_hat 近似正态且无偏. 缺点: 遇到有界参数(如相关系数<=1)
##      或强偏态分布时, 区间端点可能跑出参数空间.
##
##   2) 百分位数 (Percentile):
##        [ q_{a/2}(theta^* ) ,  q_{1-a/2}(theta^*) ]
##      直接取 bootstrap 分布的两个分位数, 自动处理偏态, 不需要 se.
##      缺点: 当 theta_hat 有偏时, 区间会"整体错位".
##
##   3) 基本 / 枢轴 (Basic, pivotal):
##        [ 2*theta_hat - q_{1-a/2}(theta^*) ,  2*theta_hat - q_{a/2}(theta^*) ]
##      来自枢轴量 theta^* - theta 的分布: 由
##        P(q_{a/2} <= theta^* - theta_hat <= q_{1-a/2}) ≈ 1-alpha
##      反解出 theta 得上式. 它把百分位数区间"关于 theta_hat 镜像翻转".
##      与百分位数区间互补: 一个偏左, 另一个就偏右.
##
##   4) Bootstrap t (studentized, 见本文件最后一节):
##        用 T^* = (theta^* - theta_hat) / se^* ,
##        区间 = [ theta_hat - q_{1-a/2}(T^*) se_hat ,
##                 theta_hat - q_{a/2}(T^*)   se_hat ]
##      理论上具有二阶精确性, 但小样本时 T^* 的分位数很不稳定.
##
##  本例: patch 数据, theta = mean(y)/mean(z).
###############################################################################

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch4/")

#NoteBook_20261116_Page21-29
## ===========================================================================
## (1) 用 boot 包一步到位: boot() 得到重复, boot.ci() 算各种区间
## ===========================================================================
library(boot)
data(patch, package = "bootstrap")

## boot 包的统计量接口: function(dat, ind), ind 为下标向量
theta.boot=function(dat, ind)
{
  y=dat[ind, 1]                  # 第 1 列 = patch$y
  z=dat[ind, 2]                  # 第 2 列 = patch$z
  mean(y)/mean(z)                # y 与 z 用同一组 ind, 保持配对
}

y=patch$y
z=patch$z
dat=cbind(y, z)                  # 合成两列矩阵, 便于按下标取行
boot.obj=boot(dat, statistic=theta.boot, R=2000)

print(boot.obj)                  # 含原始估计 t0 与 B 个重复 t
## type 说明: "norm"  = 标准正态法
##            "basic" = 基本(枢轴)法
##            "perc"  = 百分位数法
## 输出里 Level 为置信水平, Intervals 每行给出 (下限, 上限)
print(boot.ci(boot.obj, type = c("basic", "norm", "perc")))
detach(package:boot)


## ===========================================================================
## (2) 手写三种区间, 看清公式
## ===========================================================================
data(patch, package="bootstrap")
patch
n=nrow(patch)
theta.hat=mean(patch$y)/mean(patch$z)

B=2000
theta.b=rep(0, B)
for (b in 1:B)
{
  i=sample(1:n, size=n, replace=TRUE)
  y=patch$y[i]
  z=patch$z[i]
  theta.b[b]=mean(y)/mean(z)
}
theta.bias=mean(theta.b)-theta.hat    # 偏差(仅供输出参考)
theta.se=sd(theta.b)                  # bootstrap 标准误

alpha=0.05                            # 置信水平 1-alpha = 0.95

## (a) 标准正态: theta_hat +- 1.96 * se
ci1.left =theta.hat-qnorm(1-alpha/2)*theta.se
ci1.right=theta.hat+qnorm(1-alpha/2)*theta.se

## (b) 百分位数: 直接取 bootstrap 分布的 2.5% 与 97.5% 分位数
##     注意分位数函数名是 quantile, 变量名 theta.b 里的 b 是 bootstrap 的意思
ci2.left =quantile(theta.b, alpha/2)
ci2.right=quantile(theta.b, 1-alpha/2)

## (c) 基本(枢轴): 把百分位数区间关于 theta_hat 做镜像
##     下限用 97.5% 分位数, 上限用 2.5% 分位数
ci3.left =2*theta.hat-quantile(theta.b, 1-alpha/2)
ci3.right=2*theta.hat-quantile(theta.b, alpha/2)

ci.result=rbind(c(ci1.left, ci1.right), c(ci2.left, ci2.right), c(ci3.left, ci3.right))
## (原文第 2 行标签 Precentile 为 Percentile 的笔误, 不影响数值)
rownames(ci.result)=c("Normal", "Precentile", "Basic")
colnames(ci.result)=c("Left", "Right")

print(list(Est=theta.hat, Bias=theta.bias, SE=theta.se))
print(round(ci.result, 4))
## 观察: 若 theta.hat 偏小(正偏态), 百分位数区间会偏向大的一侧,
##       基本区间则偏向小的一侧; 正态区间居中但对称.

#NoteBook_20261116_Page29
## ===========================================================================
## (3) 同样的三种区间, 换成 law 数据 (相关系数 tau)
##     tau 有上界 1, 正是"正态区间可能越界"的典型例子
## ===========================================================================
library(boot)
data(law, package="bootstrap")
boot.obj=boot(law, R=2000, statistic=function(x,i){cor(x[i,1], x[i,2])})
print(boot.obj)
print(boot.ci(boot.obj, type=c("basic","norm","perc")))
detach(package:boot)



#NoteBook_20261116_Page30
## ===========================================================================
## (4) Bootstrap t (studentized) 置信区间
##  ---------------------------------------------------------------------------
##  理论: 对每个 bootstrap 样本 y 再做一个"内层 bootstrap"(R 次),
##        得到该样本的标准误 se^*, 于是
##            T^*_b = (theta^*_b - theta_hat) / se^*_b
##        用 T^* 的经验分位数代替标准正态分位数:
##            [ theta_hat - q_{1-a/2}(T^*) * se_hat ,
##              theta_hat - q_{a/2}(T^*)   * se_hat ]
##        这里 se_hat 用外层 sd(theta^*) 近似(严格做法是再做一层嵌套 bootstrap).
##
##  代价: B * R 次重抽样, 比普通 bootstrap 慢 R 倍.
##  优点: 能自动处理偏态与方差不齐, 理论上是"二阶正确"的区间.
##  缺点: 小样本下 se^* 可能极小, 使 T^* 出现极端值, 区间很不稳定.
## ===========================================================================
boot.t.ci=function(x, B=500, R=100, level=0.95, statistic)
{
  x=as.matrix(x)                 # 统一转成矩阵, 用 nrow() 取样本量
  n=nrow(x)
  stat=rep(0, B)                 # 外层: theta^*_b
  se=rep(0, B)                   # 外层: se^*_b

  ## 内层 bootstrap: 给定一个样本 y, 再重抽 R 次估计它的标准误
  ## 注意形参名也叫 x, 会在函数内部遮蔽外层的 x (这是安全的, 因为传进来的是 y)
  boot.se=function(x, R, f)
  {
    x=as.matrix(x)
    m=nrow(x)
    th=replicate(R, expr={
      i=sample(1:m, size=m, replace=TRUE)
      f(x[i, ])                  # 内层重抽样后重算统计量
      })
  return(sd(th))                 # 内层 R 个重复的标准差 = 该样本的标准误
  }

  ## 外层循环: 抽 bootstrap 样本 -> 算 theta^* -> 再算 se^*
  for (b in 1:B)
  {
    j=sample(1:n, size=n, replace=TRUE)
    y=x[j, ]                     # 第 b 个 bootstrap 样本(二维数据用行)
    stat[b]=statistic(y)         # theta^*_b
    se[b]=boot.se(y, R=R, f=statistic)   # se^*_b (内部再做 R 次)
  }

  stat0=statistic(x)             # 原始样本上的 theta_hat
  se0=sd(stat)                   # 用外层 sd 近似 se_hat

  t.stats=(stat-stat0)/se        # T^*_b
  alpha=1-level

  ## type=1 指"经验分位数"(逆经验分布函数), 对 bootstrap 这种离散分布最直接
  Qt=quantile(t.stats, c(alpha/2, 1-alpha/2), type = 1)

  ## 下面两行是原讲义的写法, 说明:
  ##   quantile() 返回 (q_{a/2}, q_{1-a/2}) 且名字为 ("2.5%","97.5%");
  ##   第一步 rev() 只把"名字"倒过来, 数值顺序不变;
  ##   第二步 rev() 把整个向量(含名字)倒过来;
  ##   两次 rev 的结果: 数值变为 (stat0 - q_{1-a/2}*se0, stat0 - q_{a/2}*se0),
  ##   名字仍正确对应 ("2.5%","97.5%"), 即所求的 bootstrap-t 区间.
  names(Qt)=rev(names(Qt))
  CI=rev(stat0-Qt*se0)

  ## 函数最后一个表达式即返回值: 长度为 2 的置信区间向量
}

#NoteBook_20261116_Page35
data(patch, package = "bootstrap")
dat=cbind(patch$y, patch$z)

## 这里的统计量只接收一个参数(矩阵), 因为 boot.t.ci 内部自己处理重抽样
stat=function(dat)
{
  mean(dat[, 1])/mean(dat[, 2])
}

## B=2000 个外层样本, 每个内部再做 R=200 次 -> 共 4e5 次重抽样
## 该函数未设随机种子, 每次运行结果会有波动
ci=boot.t.ci(dat, B=2000, R=200, statistic=stat)
print(ci)
## 输出形如:     2.5%    97.5%
##           0.xxxx  0.xxxx
