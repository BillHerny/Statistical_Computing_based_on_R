#NoteBook_20261123_Page25

###############################################################################
##  一元函数最优化 (One-dimensional optimization)
##  ---------------------------------------------------------------------------
##  目标: 求 f(x) 在 [lower, upper] 上的最大值点(或最小值点).
##
##  R 的 optimize() 是"一维 Brent 型"算法:
##    先用黄金分割法(golden section)把区间不断缩小,
##    在区间足够小、函数足够光滑时改用"抛物线插值"加速,
##    两者交替进行, 兼具稳健与速度.
##    默认精度 tol = .Machine$double.eps^0.25 ≈ 1.22e-4 (相对精度).
##
##  optimize(f, interval/lower+upper, maximum = FALSE)
##    maximum = FALSE (默认) 求最小值
##    maximum = TRUE         求最大值
##  返回 list(maximum = 最优点, objective = 最优值) 或 minimum / objective.
##
##  注意: 一维优化只能保证"局部"最优, 因此先用 plot() 看一眼形状很重要.

setwd("D:/16946/Documents/Master's_Courses/Statistic_Computing/ch5/")
##
##  示例 (教材中的例子):
##        f(x) = log( x + log x ) / log(1 + x),   x ∈ [2, 8]
##  其中 log 是自然对数, 且要求 x + log x > 0 与 1+x > 0, 区间 [2,8] 满足要求.
###############################################################################

## ===========================================================================
## (0) 先画图, 直观看看函数在 [2,8] 上的形状(是否有单峰, 最大值大概在哪儿)
## ===========================================================================
jpeg("fig1.jpeg", height=1000, width=1000, quality = 100)
x=seq(2, 8, .001)                    # 0.001 的网格, 画曲线足够光滑
y=log(x+log(x))/(log(1+x))           # 注意: log() 在 R 中是自然对数 ln
plot(x, y, type = "l")               # type="l" 表示画折线(即曲线)
dev.off()

## ===========================================================================
## (1) 用 optimize() 求最大值
##     maximum = TRUE 表示求最大值; 区间用 lower / upper 给出
## ===========================================================================
f=function(x)
{
 log(x+log(x))/log(1+x)
}
optimize(f, lower=2, upper=8, maximum = TRUE)

## 输出解释:
##   $maximum   —— 最大值点 x*
##   $objective —— 最大值 f(x*)
##
## 若想求最小值, 把 maximum 去掉(默认 FALSE) 即可:
##   optimize(f, lower=2, upper=8)
## 或者对 -f 求最大值: optimize(function(x) -f(x), lower=2, upper=8)
##
## 精度控制: 想看更多位数可加 tol=1e-12
##   optimize(f, lower=2, upper=8, maximum=TRUE, tol=1e-12)
