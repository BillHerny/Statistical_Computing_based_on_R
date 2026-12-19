#NoteBook_20261116
###############################################################################
##  水手刀法 / 刀切法 (The Jackknife)
##  ---------------------------------------------------------------------------
##  核心思想: 用"每次删掉一个观测"的办法研究估计量的性质.
##    设 theta_hat = theta_hat(x_1, ..., x_n), 记
##        theta_(i) = theta_hat(x_1, ..., x_{i-1}, x_{i+1}, ..., x_n)
##    为"去掉第 i 个观测后"的估计 (n 个这样的估计).
##
##  伪值 (pseudovalue):
##        theta~_i = n * theta_hat - (n-1) * theta_(i)
##    其平均 theta~bar = n*theta_hat - (n-1)*theta_bar_(.)
##                    = theta_hat - bias_J
##    即"偏差修正后"的估计.
##
##  偏差估计:
##        bias_J = (n-1) * ( theta_bar_(.) - theta_hat )
##    直觉: 若 theta_hat 的偏差约为 a/n 量级, 删掉一个观测后样本量变成 n-1,
##          偏差变成 a/(n-1), 两者之差 (n-1)(theta_bar_(.) - theta_hat)
##          正好把 a/n 估出来.
##
##  标准差估计:
##        se_J = sqrt( (n-1)/n * sum_i (theta_(i) - theta_bar_(.))^2 )
##             = ((n-1)/sqrt(n)) * sd(theta_(i))
##    (sd() 已含 1/(n-1), 乘上 (n-1)/sqrt(n) 就得到上式.)
##
##  与 Bootstrap 的区别: Jackknife 是"无随机性"的确定性算法 (共 n 次拟合),
##  适合 n 不太大、且估计量较光滑的情形; 对中位数这类不光滑统计量会失效,
##  Bootstrap 更通用但要抽 B 次 (通常 B >> n).
##
##  本例数据: patch (bootstrap 包), 8 个观测, 统计量 theta = mean(y)/mean(z).
###############################################################################

#NoteBook_20261116_Page6
## ===========================================================================
## (1) Jackknife estimate of bias
## ===========================================================================
data(patch, package="bootstrap")
patch                            # 8 行 2 列: y, z
n=nrow(patch)                    # n = 8

y=patch$y
z=patch$z
theta.hat=mean(y)/mean(z)        # 原始样本上的点估计

## 逐个删除第 i 个观测, 计算 theta_(i)
theta.jack=rep(0, n)
for (i in 1:n)
{
  theta.jack[i]=mean(y[-i])/mean(z[-i])
  ## y[-i]: R 的负下标表示"去掉第 i 个元素", 长度变为 n-1
  ## 注意 y 与 z 必须同时去掉第 i 个, 否则配对结构被破坏
}

## 偏差估计: 注意前面的系数是 (n-1), 不是 1
theta.bias=(n-1)*(mean(theta.jack)-theta.hat)
print(c(theta.hat, theta.bias))  # 输出: 点估计, 偏差估计

#NoteBook_20261116_Page8-12
## ===========================================================================
## (2) Jackknife estimate of standard error
##     公式同上, 只是再算一次 theta.jack; (1)(2) 通常合在一起写.
## ===========================================================================
data(patch, package="bootstrap")
patch
n=nrow(patch)

y=patch$y
z=patch$z
theta.hat=mean(y)/mean(z)

theta.jack=rep(0, n)
for (i in 1:n)
{
  theta.jack[i]=mean(y[-i])/mean(z[-i])
}
theta.bias=(n-1)*(mean(theta.jack)-theta.hat)

## 标准差: ((n-1)/sqrt(n)) * sd(theta_(i))
##   sd(theta.jack) 分母是 (n-1), 乘上 (n-1)/sqrt(n) 后
##   等价于 sqrt((n-1)/n * sum (theta_(i) - theta_bar)^2)
theta.se=((n-1)/sqrt(n))*sd(theta.jack)
print(c(theta.hat, theta.bias, theta.se))
## 输出依次为: 点估计 theta_hat / 偏差估计 / 标准误估计


## ---------------------------------------------------------------------------
## 附: 用伪值验证两个公式的等价性 (不改变上面结果, 仅供对照)
##   伪值 theta~_i = n*theta.hat - (n-1)*theta_(i)
##   mean(theta~) - theta.hat 应等于 -bias_J
##   sd(theta~)/sqrt(n)       应等于  se_J
## ---------------------------------------------------------------------------
theta.pseudo = n*theta.hat - (n-1)*theta.jack
cat("verify: mean(pseudo) - theta.hat =", mean(theta.pseudo)-theta.hat,
    " ( = -bias_J =", -theta.bias, ")\n")
cat("verify: sd(pseudo)/sqrt(n)      =", sd(theta.pseudo)/sqrt(n),
    " ( = se_J   =", theta.se, ")\n")
