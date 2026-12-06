### 第5章习题（Ch5ex.pdf）解答
### 对应教材代码：
###   Ch51_Root.r —— 二分法、Brent 法（uniroot / polyroot）、Newton 法
###   Ch52_Opt.r  —— 一元优化 optimize()
###   Ch53_MLE.r  —— 极大似然估计 stats4::mle
### 统一取 eps = .Machine$double.eps^0.25 ≈ 1.22e-4 作为收敛精度


## ============================================================
## 题1：求解方程 f(x) = x^3 - 2x - 5 = 0
##      先定根所在区间：f(2) = 8-4-5 = -1 < 0
##                      f(3) = 27-6-5 = 16 > 0
##      故 [2,3] 内至少有一个根（本题三次方程只有这一个实根）
## ============================================================
f1 = function(x) x^3 - 2*x - 5

## ---- (1) 二分法 ----
## 用区间中点不断把有根区间折半，以“区间长度 < eps”作为停止准则
bisection = function(fun, b0, b1, eps = .Machine$double.eps^0.25, iter.max = 1000)
{
  r = c(b0, (b0 + b1)/2, b1)        # r[1] < r[2] < r[3]，r[2] 为当前中点
  y = fun(r)
  if (y[1]*y[3] > 0)
    stop("f does not have opposite sign at endpoints")

  it = 0
  while (it < iter.max & (r[3] - r[1]) > eps)
  {
    it = it + 1

    # 根在异号的那一半区间里
    if (y[1]*y[2] < 0)
    {
      r[3] = r[2]
      y[3] = y[2]
    } else
    {
      r[1] = r[2]
      y[1] = y[2]
    }

    r[2] = (r[1] + r[3])/2
    y[2] = fun(r[2])

    cat(sprintf("%3d  x = %.10f  f(x) = % .3e  width = %.3e\n",
                it, r[2], y[2], r[3] - r[1]))
  }
  return(list(root = r[2], f.root = y[2], iter = it))
}

res1 = bisection(f1, 2, 3)
print(res1)

## ---- (2) Brent 法 ----
## uniroot() 即 Brent 法：在异号区间上交替使用二分/割线/逆二次插值
## 默认 tol = .Machine$double.eps^0.25，对本题只能给到约 5 位有效数字，
## 这里把 tol 收紧到 1e-10 以便和二分法、polyroot 对齐
res2 = uniroot(f1, lower = 2, upper = 3, tol = 1e-10)
print(res2)

## 参照：polyroot()（Jenkins-Traub，专解多项式）
## 系数按 0,1,2,...,degree 次幂排列：-5 - 2x + 0x^2 + x^3
pr = polyroot(c(-5, -2, 0, 1))
print(pr)
cat("polyroot 的实根 =", Re(pr[abs(Im(pr)) < 1e-8]), "\n")

cat("\n题1 结果汇总（真根 ≈ 2.09455148）：\n")
cat(sprintf("  二分法   : %.8f  (iter = %d)\n", res1$root, res1$iter))
cat(sprintf("  Brent 法 : %.8f  (iter = %d)\n", res2$root, res2$iter))
cat(sprintf("  polyroot : %.8f\n", Re(pr[abs(Im(pr)) < 1e-8])))


## ============================================================
## 题2：求 f(x) = -x^2 + x + 1/4 的极值
##      f'(x) = -2x + 1 = 0  =>  x* = 1/2，f(x*) = 1/2（最大值）
## ============================================================
f2 = function(x) -x^2 + x + 1/4

## ---- (1) 一维优化方法：optimize() ----
## optimize() 在括号区间上用黄金分割 + 抛物线插值（R 版 Brent 型一维搜索）
opt1 = optimize(f2, lower = -5, upper = 5, maximum = TRUE)
print(opt1)
cat("  最大值点 =", opt1$maximum, "  最大值 =", opt1$objective, "\n")

## 画图确认
jpeg("fig_ch5ex_opt.jpeg", height = 800, width = 1200, quality = 100)
curve(f2, from = -5, to = 5,
      xlab = "x", ylab = "f(x)", main = expression(f(x) == -x^2 + x + 1/4))
points(opt1$maximum, opt1$objective, pch = 19, cex = 1.5, col = "red")
dev.off()

## ---- (2) Newton 法 ----
## 求极值 => 求 f'(x) = 0 的根，迭代格式 x_{k+1} = x_k - f'(x_k)/f''(x_k)
d1 = function(x) -2*x + 1      # f'(x)
d2 = function(x) -2            # f''(x)

newton = function(gr, hess, b0, eps = .Machine$double.eps^0.25, iter.max = 1000)
{
  b1 = b0 + 1                  # 任取一个与 b0 不同的初值，进入循环
  it = 0
  while (it < iter.max & abs(b1 - b0) > eps)
  {
    it = it + 1
    b0 = b1
    b1 = b0 - gr(b0)/hess(b0)
    cat(sprintf("%3d  x = %.10f  f(x) = %.10f  |dx| = %.3e\n",
                it, b1, f2(b1), abs(b1 - b0)))
  }
  return(list(root = b1, f.root = f2(b1), iter = it))
}

## 二次函数用 Newton 法一步到底（d2 为常数，等价于直接代入顶点公式）
res3 = newton(d1, d2, 10)
print(res3)

cat("\n题2 结果汇总：\n")
cat("  optimize() : x* =", opt1$maximum, "  f(x*) =", opt1$objective, "\n")
cat("  Newton     : x* =", res3$root,   "  f(x*) =", res3$f.root, "  iter =", res3$iter, "\n")


## ============================================================
## 题3：Poisson(lambda) 样本，用 stats4::mle 求 lambda 的 MLE
##      对数似然  l(lambda) = sum x_i * log(lambda) - n*lambda - sum log(x_i!)
##      解析解    lambda.hat = mean(x)
## ============================================================
set.seed(999)
n = 100
lambda.true = 3
x = rpois(n, lambda.true)

## mle() 要求输入“负对数似然”，并给出参数初值
## （函数形参的默认值就是初值，与讲义 mlogL 的写法一致）
nlogL = function(lambda = 1)
{
  -(sum(x)*log(lambda) - n*lambda - sum(lgamma(x + 1)))
}

library(stats4)
fit = mle(nlogL, start = list(lambda = 1))
summary(fit)

cat("  真实值 lambda  =", lambda.true, "\n")
cat("  样本均值 mean(x) =", mean(x), "   （即 lambda 的解析 MLE）\n")
cat("  mle() 估计 lambda.hat =", coef(fit), "\n")
