
#NoteBook_20261116_Page13
###############################################################################
##  Jackknife-after-Bootstrap (JAB) 自助法的刀切法
##  ---------------------------------------------------------------------------
##  要解决的问题:
##    用 bootstrap 得到标准误 se_B = sd(theta_hat^*(1..B)) 之后,
##    如何评价 "se_B 这个估计本身有多准"? 也就是求
##        se( se_B )        <- 标准误的标准误
##
##  笨办法: 嵌套 bootstrap (两层 bootstrap), 需要 B*R 次重抽样, 代价高.
##  JAB 的巧办法 (Efron & Tibshirani, 1993, Ch.9):
##    在已经做过的 B 次重抽样中, "没抽到第 i 个观测" 的那些样本,
##    恰好就等价于 "在原样本去掉第 i 个观测后" 做的 bootstrap!
##    于是:
##      step 1  做一次普通 bootstrap, 并把每次抽中的下标存进 indices;
##      step 2  对每个 i, 只保留"不含 i"的那些重复, 算一个 se_J[i];
##              se_J[1..n] 就是 n 个 "删除一个观测后的 bootstrap 标准误";
##      step 3  对 se_J[1..n] 套用 jackknife 标准差公式:
##              se(se_B) = ((n-1)/sqrt(n)) * sd(se_J[1..n]).
##
##  为什么省事: 只做了 B 次重抽样(B=2000), 却得到 n 个"近似独立"的标准误.
##  成本: 每个 i 只能用到约 B*(1-1/n)^n ≈ 0.368*B 个重复 (n 大时),
##        样本量小时(如 n=8) 每个 i 还能留下约 B*(7/8)^8 ≈ 0.344*B 个.
##
##  本例: patch 数据, theta = mean(y)/mean(z).
###############################################################################

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch4/")


data(patch, package = "bootstrap")
n = nrow(patch)                  # n = 8
y = patch$y
z = patch$z

## ===========================================================================
## step 1: 先跑一遍 bootstrap, 同时把每次的"下标"存下来
##         这一步和普通 bootstrap 唯一的差别就是多了 indices 矩阵.
## ===========================================================================
B = 2000
indices = matrix(0, nrow = B, ncol = n)   # 第 b 行 = 第 b 次重抽样抽中的下标
theta.b = rep(0, B)                       # 第 b 次重抽样的 theta^*
for (b in 1:B)
{
  i = sample(1:n, size = n, replace = TRUE)
  indices[b, ] = i                        # <<< 关键: 记录下标, 后面要用

  y = patch$y[i]                          # 用下标取 y (与 z 配对)
  z = patch$z[i]
  theta.b[b] = mean(y) / mean(z)
}

## ===========================================================================
## step 2: Jackknife-after-Bootstrap
##         第 i 个 jackknife 重复 = "只用那些没有抽到观测 i 的 bootstrap 样本"
##         算出的 sd(theta^*).
## ===========================================================================
se.jack = rep(0, n)
for (i in 1:n)
{
  #in i-th replicate omit all samples with x[i]

  ## apply(indices, 1, ...) 对每一行(即每一次重抽样)作用函数:
  ##   k 是第 b 行的下标向量(长度 n),
  ##   any(k == i) 判断这一行里是否出现观测 i,
  ##   !any(...)  取反, 为 TRUE 表示"第 b 个样本不含 i".
  ## (1:B)[...] 取出满足条件的那些 b.
  keep = (1:B)[apply(indices, 1, FUN = function(k) {!any(k == i)})]

  ## 用剩下的这些重复算标准误 => 相当于"去掉观测 i 之后的 bootstrap 标准误"
  se.jack[i] = sd(theta.b[keep])
}

## ===========================================================================
## step 3: 给出 se_B 和它的标准误 se(se_B)
## ===========================================================================
se.boot=sd(theta.b)                          # 普通 bootstrap 标准误
jab.se=((n-1)/sqrt(n))*sd(se.jack)           # JAB 估计的 se(se_B)
print(c(se.boot, jab.se))
## 输出: (bootstrap 标准误, 标准误的标准误)
## 后者可直接用于比较两种 bootstrap 方案是否"差别显著",
## 也可用于判断 B 取得够不够大.

## 补充: 每个 jackknife 重复实际用到的重复次数(肉眼可见 ~0.34*B)
cat("replicates used per jackknife group:\n")
print(sapply(1:n, function(i)
  sum(apply(indices, 1, FUN = function(k) !any(k == i)))))
