### 第2章习题：Monte Carlo 积分与方差缩减
### 题1、2 对应 Ch22_MC.r；题3 对应 Ch23_VR.r 的对偶变量法；
### 题4 对应 Ch23_VR.r 的重要抽样法

set.seed(999)
m = 10000                    # Monte Carlo 重复次数

## ============================================================
## 题1：用 U(0,x) 抽样估计标准正态分布函数 Φ(x)
##   Φ(x) = 0.5 + ∫_0^x φ(t) dt
##         = 0.5 + x * E[φ(U)],  U ~ U(0,x)
## ============================================================
Phi.MC = function(x, m = 10000)
{
  u = runif(m, min = 0, max = x)     # 生成 U(0,x)
  g = x * dnorm(u)                   # x * φ(u)
  c(estimate = 0.5 + mean(g), variance = var(g)/m)
}

x.grid = seq(0.1, 2.5, length = 10)
res1 = t(sapply(x.grid, Phi.MC, m = m))
res1 = cbind(x = x.grid, res1, Phi = pnorm(x.grid),
             error = res1[, "estimate"] - pnorm(x.grid))

cat("\n题1(1)(2)：Φ(x) 的 Monte Carlo 估计与 pnorm 比较 (m = 10000)\n")
out1 = data.frame(x = res1[, "x"], estimate = res1[, "estimate"],
                  Phi = res1[, "Phi"], error = res1[, "error"],
                  variance = signif(res1[, "variance"], 3))
print(out1, row.names = FALSE, digits = 5)

## 题1(3)：Φ(2) 的估计及估计的方差
r2 = Phi.MC(2, m)
cat("\n题1(3)：Φ(2) 的估计\n")
cat("估计值   =", r2["estimate"], "\n")
cat("方差估计 =", r2["variance"], "\n")
cat("标准误   =", sqrt(r2["variance"]), "\n")
cat("95% CI   = [", r2["estimate"] - 1.96*sqrt(r2["variance"]), ",",
    r2["estimate"] + 1.96*sqrt(r2["variance"]), "]\n")
cat("pnorm(2) =", pnorm(2), "\n")

## 图：MC 估计与 pnorm 比较
jpeg("fig_ch2ex_phi.jpeg", height = 800, width = 1200, quality = 100)
plot(x.grid, res1[, "Phi"], type = "l", lwd = 2,
     xlab = "x", ylab = expression(Phi(x)),
     main = "Monte Carlo estimate of Phi(x)")
points(x.grid, res1[, "estimate"], pch = 19)
segments(x.grid, res1[, "estimate"] - 1.96*sqrt(res1[, "variance"]),
         x.grid, res1[, "estimate"] + 1.96*sqrt(res1[, "variance"]))
legend("bottomright", c("pnorm(x)", "MC estimate"),
       lty = c(1, NA), pch = c(NA, 19))
dev.off()

## ============================================================
## 题2：θ = ∫_0^{0.5} e^{-x} dx
## ============================================================
theta.true = 1 - exp(-0.5)

## (1) 从 U(0,0.5) 抽样：θ̂ = 0.5 * mean(exp(-U))
u  = runif(m, min = 0, max = 0.5)
g1 = 0.5 * exp(-u)
theta1 = mean(g1)
var1   = var(g1) / m

## (2) 从指数分布 Exp(1) 抽样：θ = P(X <= 0.5)
x2 = rexp(m, rate = 1)
g2 = as.numeric(x2 <= 0.5)
theta2 = mean(g2)
var2   = var(g2) / m

cat("\n题2：θ = ∫_0^{0.5} e^{-x} dx 的两种估计 (真值 =", theta.true, ")\n")
cat("(1) U(0,0.5) 抽样 : 估计 =", theta1, " 方差估计 =", var1, "\n")
cat("(2) Exp(1) 抽样   : 估计 =", theta2, " 方差估计 =", var2, "\n")
cat("方差比 var1/var2 =", var1/var2, "\n")

## 用 N=1000 次独立重复验证方差的估计
N = 1000
e1 = e2 = numeric(N)
for (i in 1:N)
{
  u  = runif(m, min = 0, max = 0.5)
  e1[i] = mean(0.5 * exp(-u))
  x2 = rexp(m, rate = 1)
  e2[i] = mean(x2 <= 0.5)
}
cat("经验方差(1000次重复): U(0,0.5) =", var(e1),
    " ; Exp(1) =", var(e2), "\n")

## 备注：若采用 (0,0.5) 上的截断指数分布
##   f(x) = e^{-x}/(1-e^{-0.5}), 0 < x < 0.5,
## 则 g(x)/f(x) = 1-e^{-0.5} 为常数，理论上方差为 0；
## 但抽样需要知道归一化常数 1-e^{-0.5}（正是待估积分），实际不可行。

## ============================================================
## 题3：对偶变量法估计 ∫_0^1 e^{-x}/(1+x^2) dx
## ============================================================
g3 = function(x) exp(-x) / (1 + x^2)

u = runif(m/2)
pair = (g3(u) + g3(1 - u)) / 2       # 每对 (u, 1-u) 的平均
theta.anti = mean(pair)
var.anti   = var(pair) / (m/2)       # 对偶估计量的方差估计

v = g3(runif(m))                     # 简单 MC 作对比
theta.simple = mean(v)
var.simple   = var(v) / m

cat("\n题3：对偶变量法估计 ∫_0^1 e^{-x}/(1+x^2) dx\n")
cat("对偶变量估计   =", theta.anti, " 方差估计 =", var.anti,
    " 标准误 =", sqrt(var.anti), "\n")
cat("简单 MC 估计   =", theta.simple, " 方差估计 =", var.simple, "\n")
cat("方差缩减比例   =", (var.simple - var.anti)/var.simple, "\n")

## 独立重复模拟验证
N = 1000
a.est = s.est = numeric(N)
for (i in 1:N)
{
  u = runif(m/2)
  a.est[i] = mean((g3(u) + g3(1 - u)) / 2)
  s.est[i] = mean(g3(runif(m)))
}
cat("经验方差(1000次重复): 对偶 =", var(a.est),
    " ; 简单 MC =", var(s.est), "\n")
cat("经验方差缩减比例 =", (var(s.est) - var(a.est))/var(s.est), "\n")

## ============================================================
## 题4：重要抽样法估计 ∫_1^∞ x^2/√(2π) e^{-x^2/2} dx
## ============================================================
g4 = function(x) x^2 * dnorm(x)
theta4.true = integrate(g4, 1, Inf)$value

## (a) 简单 MC（作对比）：X ~ N(0,1)
z  = rnorm(m)
y0 = z^2 * (z >= 1)
est0 = mean(y0)
se0  = sd(y0) / sqrt(m)

## (b) 重要抽样 1：平移指数分布 f1(x)=e^{-(x-1)}, x>=1
x1 = 1 + rexp(m, rate = 1)
w1 = x1^2 * dnorm(x1) / exp(-(x1 - 1))
est1 = mean(w1)
se1  = sd(w1) / sqrt(m)

## (c) 重要抽样 2：截断正态 f2(x)=φ(x)/(1-Φ(1)), x>=1
p1 = 1 - pnorm(1)
u  = runif(m)
x2 = qnorm(pnorm(1) + u * p1)        # 逆变换抽取截断正态
w2 = x2^2 * p1
est2 = mean(w2)
se2  = sd(w2) / sqrt(m)

## (d) 重要抽样 3：f3(x)=x e^{-(x^2-1)/2}, x>=1
##     令 X = sqrt(1+2Y), Y~Exp(1)，则权重为 x e^{-1/2}/sqrt(2π)
x3 = sqrt(1 + 2 * rexp(m, rate = 1))
w3 = x3 * exp(-0.5) / sqrt(2*pi)
est3 = mean(w3)
se3  = sd(w3) / sqrt(m)

cat("\n题4：∫_1^∞ x^2 φ(x) dx 的重要抽样估计 (真值 =", theta4.true, ")\n")
res4 = data.frame(
  method   = c("简单 MC", "平移指数 f1", "截断正态 f2", "线性权重 f3"),
  estimate = c(est0, est1, est2, est3),
  se       = c(se0, se1, se2, se3),
  variance = c(se0^2, se1^2, se2^2, se3^2),
  reduction = 1 - c(se0^2, se1^2, se2^2, se3^2)/se0^2
)
print(res4, row.names = FALSE, digits = 5)

## 图：被积函数与重要抽样密度、以及 g/f 比值
xx = seq(1, 6, length = 500)
gg = xx^2 * dnorm(xx)
f1 = exp(-(xx - 1))
f2 = dnorm(xx) / p1
f3 = xx * exp(-(xx^2 - 1)/2)

jpeg("fig_ch2ex_is.jpeg", height = 800, width = 1600, quality = 100)
par(mfrow = c(1, 2))
plot(xx, gg, type = "l", lwd = 2, ylim = c(0, 1.7),
     xlab = "x", ylab = "", main = "Integrand and importance densities")
lines(xx, f1, lty = 2, lwd = 2, col = "red")
lines(xx, f2, lty = 3, lwd = 2, col = "blue")
lines(xx, f3, lty = 4, lwd = 2, col = "green")
legend("topright", c("g(x)", "f1: shifted exp", "f2: truncated normal",
                     "f3: linear weight"),
       lty = 1:4, col = c("black", "red", "blue", "green"), lwd = 2)

plot(xx, gg/f1, type = "l", lwd = 2, col = "red", ylim = c(0, 3.2),
     xlab = "x", ylab = "", main = "Ratios g/f")
lines(xx, gg/f2, lty = 3, lwd = 2, col = "blue")
lines(xx, gg/f3, lty = 4, lwd = 2, col = "green")
legend("topright", c("g/f1", "g/f2", "g/f3"),
       lty = c(2, 3, 4), col = c("red", "blue", "green"), lwd = 2)
dev.off()
