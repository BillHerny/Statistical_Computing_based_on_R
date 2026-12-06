###############################################################################
##  第 4 章 习题解答  Solutions to Chapter 4 Exercises (Ch4ex.pdf)
##  ---------------------------------------------------------------------------
##  题 1  law 数据 (bootstrap 包, 15 所法学院)
##        (1) tau = cor(LSAT, GPA) 的点估计
##        (2) tau 偏差的 Jackknife 估计
##        (3) tau 标准差的 Jackknife 估计
##  题 2  aircondit 数据 (boot 包, 12 个空调故障间隔, X ~ Exp(lambda))
##        (1) 故障率 lambda 的极大似然估计 lambda_hat = 1 / xbar
##        (2) lambda_hat 偏差与标准差的 Bootstrap 估计
##        (3) Jackknife-after-Bootstrap 估计"标准差的 Bootstrap 估计"的标准差
##        (4) 平均间隔 1/lambda 的 95% 标准正态 / 百分位数 / 基本 Bootstrap 区间
##  题 3  law 数据 tau 的 Bootstrap t (studentized) 置信区间
##
##  运行: D:\R\R-4.6.1\bin\Rscript.exe Ch4ex.r
###############################################################################

## ---- 环境准备 (setup) ------------------------------------------------------
## 把工作目录切到脚本所在目录, 保证 jpeg 图保存到本文件旁边
## (switch to the script's folder so the figures land next to this file)
if (!interactive()) {
  .args = commandArgs(trailingOnly = FALSE)
  .file = sub("^--file=", "", .args[grep("^--file=", .args)])
  if (length(.file) == 1L) setwd(dirname(normalizePath(.file)))
}

suppressPackageStartupMessages({
  library(bootstrap)   # law / patch 数据; 也提供 bootstrap() 函数
  library(boot)        # aircondit 数据; boot() / boot.ci()
})

## 小工具 (helpers)
fmt  = function(x, d = 4) formatC(x, format = "f", digits = d)
line = function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
## 800x800 + quality 100, 与本章其它脚本风格一致
save_fig = function(file, expr) {
  jpeg(file, height = 800, width = 800, quality = 100)
  on.exit(dev.off(), add = TRUE)
  expr
}

###############################################################################
##  题 1  law 数据: 相关系数 tau 的 Jackknife 偏差与标准差
##  ---------------------------------------------------------------------------
##  数据: 15 所法学院的 LSAT (平均入学考试成绩) 与 GPA (本科平均绩点)
##  参数: tau = cor(LSAT, GPA);  估计: tau_hat = 样本相关系数
##
##  Jackknife = 每次删掉 1 个观测, 共得 n 个"删除一个"估计 tau_(i)
##    伪值 (pseudovalue): tau~_i = n*tau_hat - (n-1)*tau_(i)
##    偏差:   bias_J = (n-1) * ( mean(tau_(i)) - tau_hat )
##                     = mean(tau~_i) - tau_hat
##    标准差: se_J   = sqrt( sum(tau~_i - mean(tau~_i))^2 / (n*(n-1)) )
##                   = ((n-1) / sqrt(n)) * sd(tau_(i))      <- 本章代码用的形式
###############################################################################
line()
cat("题 1  law 数据: tau = cor(LSAT, GPA)\n")
line()

data(law, package = "bootstrap")
print(law)                        # 15 行 2 列: LSAT, GPA
n1   = nrow(law)                  # n = 15
LSAT = law$LSAT
GPA  = law$GPA

## ---- (1) 点估计 -------------------------------------------------------------
tau.hat = cor(LSAT, GPA)

## ---- (2)(3) 逐个删除观测 ---------------------------------------------------
tau.jack = numeric(n1)
for (i in 1:n1) {
  tau.jack[i] = cor(LSAT[-i], GPA[-i])      # 删除第 i 个观测后重算
}

tau.pseudo = n1 * tau.hat - (n1 - 1) * tau.jack   # 伪值 (仅用于核对公式)

bias.jack = (n1 - 1) * (mean(tau.jack) - tau.hat)  # (2) 偏差
se.jack   = ((n1 - 1) / sqrt(n1)) * sd(tau.jack)   # (3) 标准差

cat("\n(1) tau_hat             =", fmt(tau.hat), "\n")
cat("(2) Jackknife 偏差估计  =", fmt(bias.jack), "\n")
cat("(3) Jackknife 标准差    =", fmt(se.jack), "\n")
## 恒等式: bias-corrected 估计 theta_tilde = mean(pseudo) = tau_hat - bias_J
cat("    核对 mean(pseudo)-tau_hat =", fmt(mean(tau.pseudo) - tau.hat),
    " (= -偏差估计, 即偏差修正后估计 - tau_hat)\n")
cat("    tau_(i) 范围: [", fmt(min(tau.jack)), ", ", fmt(max(tau.jack)),
    "]\n", sep = "")

## 附带: 再用 Bootstrap 算一次标准差, 与 Jackknife 互相印证
## (supplementary cross-check, 题面未要求)
set.seed(4)
B1 = 2000
tau.boot = numeric(B1)
for (b in 1:B1) {
  i = sample(1:n1, size = n1, replace = TRUE)
  tau.boot[b] = cor(LSAT[i], GPA[i])
}
cat("    参考: Bootstrap 标准差 =", fmt(sd(tau.boot)),
    "; Bootstrap 偏差 =", fmt(mean(tau.boot) - tau.hat), "\n")
cat("    结论: tau_hat 偏差很小 (|bias| < 0.01), 标准差约 0.13 ~ 0.14\n")

save_fig("fig_ch4ex1.jpeg",
  hist(tau.boot, prob = TRUE, breaks = 40, col = "grey85",
       main = "Bootstrap distribution of tau (B = 2000)",
       xlab = expression(hat(tau)^"*"))
)

###############################################################################
##  题 2  aircondit 数据: 指数分布 Exp(lambda) 的故障率
##  ---------------------------------------------------------------------------
##  X_1,...,X_n ~ Exp(lambda), f(x) = lambda*exp(-lambda*x)
##  对数似然  l(lambda) = n*log(lambda) - lambda*sum(x)
##  score 方程 n/lambda - sum(x) = 0  =>  lambda_hat = n/sum(x) = 1/xbar
##  (l'' = -n/lambda^2 < 0, 故为极大值点)
##  平均故障间隔 theta = 1/lambda, 其 MLE 即 theta_hat = xbar = 108.0833
###############################################################################
line()
cat("题 2  aircondit 数据: Exp(lambda) 的故障率\n")
line()

data(aircondit, package = "boot")
x  = aircondit$hours
n2 = length(x)
print(x)

## ---- (1) MLE ---------------------------------------------------------------
xbar       = mean(x)
lambda.hat = 1 / xbar                  # = n / sum(x)
cat("\n(1) sum(x) =", fmt(sum(x), 2), ", xbar =", fmt(xbar, 4),
    " ==> lambda_hat =", fmt(lambda.hat, 6), "\n")

## ---- (2) Bootstrap 偏差与标准差 -------------------------------------------
##  bias_B = mean(lambda_hat^*) - lambda_hat   (用 bootstrap 分布均值代替 E_*)
##  se_B   = sd(lambda_hat^*)
set.seed(999)
B2         = 2000
lambda.b   = numeric(B2)
indices    = matrix(0L, nrow = B2, ncol = n2)   # 存下标, 第 (3) 问要用

for (b in 1:B2) {
  i = sample(1:n2, size = n2, replace = TRUE)   # size = n 的有放回抽样
  indices[b, ] = i
  lambda.b[b]  = 1 / mean(x[i])                 # 在 bootstrap 样本上重算 MLE
}

bias.boot = mean(lambda.b) - lambda.hat
se.boot   = sd(lambda.b)

cat("(2) Bootstrap 偏差   =", fmt(bias.boot, 6), "\n")
cat("    Bootstrap 标准差 =", fmt(se.boot, 6), "\n")
cat("    (理论: lambda_hat 的偏差 = lambda/(n-1) =",
    fmt(lambda.hat / (n2 - 1), 6), ", 方向向上 -> bootstrap 也给出正的偏差)\n")

## ---- (3) Jackknife-after-Bootstrap (JAB) ----------------------------------
## 目标: se_B 本身也是估计量, 它自己的标准差 sd(se_B) 有多大?
## 直接做嵌套 bootstrap 代价是 B*R; JAB 的做法:
##   第 i 个 jackknife 重复 = 只用"没有抽到第 i 个观测"的那些 bootstrap 样本,
##   算出 se_J[i] = sd(lambda_hat^* | b: i 不在第 b 个样本里);
##   再对 se_J[1..n] 套 jackknife 方差公式.
se.jack.rep = numeric(n2)
cnt.used    = integer(n2)
for (i in 1:n2) {
  keep = (1:B2)[apply(indices, 1, FUN = function(k) !any(k == i))]
  cnt.used[i]    = length(keep)
  se.jack.rep[i] = sd(lambda.b[keep])
}
## jackknife 方差: ((n-1)/n) * sum (se_J[i] - mean)^2  =>  开方
jab.se = ((n2 - 1) / sqrt(n2)) * sd(se.jack.rep)

## 参考: 直接对 lambda_hat 做 jackknife 得到标准差 (非 bootstrap 版本)
lambda.jack = numeric(n2)
for (i in 1:n2) lambda.jack[i] = 1 / mean(x[-i])
se.lambda.jack = ((n2 - 1) / sqrt(n2)) * sd(lambda.jack)

cat("(3) JAB: se(se_B) 的估计       =", fmt(jab.se, 6), "\n")
cat("    每个 jackknife 重复用到的 bootstrap 样本数:", cnt.used[1], "/", B2, "\n")
cat("    se_J[i] 的样本标准差 sd(se_J) =", fmt(sd(se.jack.rep), 6),
    " (乘 (n-1)/sqrt(n) =", fmt((n2 - 1) / sqrt(n2), 4), " 后即 JAB 估计)\n")
cat("    参考: 直接 jackknife 给的 lambda_hat 标准差 =",
    fmt(se.lambda.jack, 6), "\n")

## ---- (4) 1/lambda (平均故障间隔) 的三种 95% Bootstrap 区间 ----------------
## theta = 1/lambda, theta_hat = xbar; theta^*_b = 1/lambda^*_b = mean(x^*_b)
##   标准正态 Normal:      theta_hat +- z_{1-alpha/2} * se_B
##   百分位数 Percentile:  [ q_{alpha/2}(theta^*), q_{1-alpha/2}(theta^*) ]
##   基本 Basic (pivotal): [ 2*theta_hat - q_{1-alpha/2}, 2*theta_hat - q_{alpha/2} ]
theta.hat = xbar
theta.b   = 1 / lambda.b
alpha     = 0.05
z         = qnorm(1 - alpha / 2)

ci.norm  = c(theta.hat - z * sd(theta.b), theta.hat + z * sd(theta.b))
ci.perc  = as.numeric(quantile(theta.b, c(alpha / 2, 1 - alpha / 2)))
ci.basic = c(2 * theta.hat - ci.perc[2], 2 * theta.hat - ci.perc[1])

## 参考: 指数分布的精确区间  2*n*lambda_hat/lambda ~ chi^2_{2n}
##   =>  1/lambda 的区间 = [ chi^2_{2n,alpha/2}, chi^2_{2n,1-alpha/2} ]/(2*n*lambda_hat)
ci.exact = c(qchisq(alpha / 2, df = 2 * n2),
             qchisq(1 - alpha / 2, df = 2 * n2)) / (2 * n2 * lambda.hat)

ci.tab = rbind("标准正态 Normal"     = ci.norm,
               "百分位数 Percentile" = ci.perc,
               "基本 Basic"          = ci.basic,
               "精确 Exact (参考)"   = ci.exact)
colnames(ci.tab) = c("Lower", "Upper")
ci.tab = cbind(ci.tab, Length = ci.tab[, 2] - ci.tab[, 1])

cat("\n(4) theta_hat = xbar =", fmt(theta.hat, 4),
    ", Bootstrap SE =", fmt(sd(theta.b), 4), "\n")
cat("    95% 置信区间:\n")
print(round(ci.tab, 4))

save_fig("fig_ch4ex2.jpeg", {
  hist(theta.b, prob = TRUE, breaks = 40, col = "grey85",
       main = "Bootstrap distribution of theta = 1/lambda (95% intervals)",
       xlab = expression(hat(theta)^"*"), xlim = range(ci.tab[, 1:2]))
  abline(v = theta.hat, lwd = 2)
  cols = c("blue", "darkgreen", "red", "purple")
  for (k in 1:4) abline(v = ci.tab[k, 1:2], col = cols[k], lty = k, lwd = 2)
  legend("topright", legend = c("Normal", "Percentile", "Basic",
                               "Exact (reference)"),
         col = cols, lty = 1:4, lwd = 2, bty = "n", cex = 0.85)
})

###############################################################################
##  题 3  law 数据: tau 的 Bootstrap t (studentized) 置信区间
##  ---------------------------------------------------------------------------
##  t 统计量  T^*_b = (tau^*_b - tau_hat) / se^*_b
##    se^*_b: 在"每一个 bootstrap 样本内部"再做 R 次重抽样得到 (嵌套 bootstrap)
##  区间  [ tau_hat - q_{1-alpha/2}(T^*) * se_hat ,
##          tau_hat - q_{alpha/2}(T^*) * se_hat ]
##  se_hat 用外层 sd(tau^*_b) 近似
###############################################################################
line()
cat("题 3  law 数据: tau 的 Bootstrap t 置信区间\n")
line()

## 与 Ch44_BCI.r 的 boot.t.ci() 同一思想, 增加了 drop = FALSE 与退化样本处理
boot.t.ci = function(x, B = 2000, R = 200, level = 0.95, statistic, seed = NULL)
{
  if (!is.null(seed)) set.seed(seed)
  x = as.matrix(x)
  n = nrow(x)
  stat = numeric(B)                  # tau^*_b
  se   = numeric(B)                  # se^*_b

  ## 内层 bootstrap: 给一个给定的样本估一个标准误
  boot.se = function(y, R, f) {
    m  = nrow(y)
    th = replicate(R, {
      i = sample(1:m, size = m, replace = TRUE)
      f(y[i, , drop = FALSE])
    })
    sd(th)
  }

  for (b in 1:B) {
    j = sample(1:n, size = n, replace = TRUE)   # 外层: 抽 size = n 的样本
    y = x[j, , drop = FALSE]
    stat[b] = statistic(y)                      # 该样本上的 tau^*
    se[b]   = boot.se(y, R, statistic)          # 该样本内部再算标准误
  }

  stat0 = statistic(x)                          # 原始样本 tau_hat
  se0   = sd(stat)                              # 用外层 sd 近似 se_hat
  t.st = (stat - stat0) / se

  ## 少数重抽样里 se^* 可能为 0 或 NA (只有两三个不同观测的退化样本), 需剔除
  ok    = is.finite(t.st)
  alpha = 1 - level
  Qt    = quantile(t.st[ok], c(alpha / 2, 1 - alpha / 2), type = 1)
  ci    = c(stat0 - Qt[2] * se0, stat0 - Qt[1] * se0)
  names(ci) = c(paste0(100 * alpha / 2, "%"), paste0(100 * (1 - alpha / 2), "%"))

  list(estimate = stat0, se = se0, n.valid = sum(ok), n.total = B,
       t.quantiles = Qt, ci = ci, boot = stat, boot.se = se)
}

tau.stat = function(dat) cor(dat[, 1], dat[, 2])
dat.law  = cbind(LSAT, GPA)

res.t = boot.t.ci(dat.law, B = 2000, R = 200, level = 0.95,
                  statistic = tau.stat, seed = 999)

cat("tau_hat =", fmt(res.t$estimate), ", se_hat = sd(tau^*) =",
    fmt(res.t$se), "\n")
cat("有效 t 统计量:", res.t$n.valid, "/", res.t$n.total, "\n")
cat("T^* 的 2.5% / 97.5% 分位数:", fmt(res.t$t.quantiles[1]), "/",
    fmt(res.t$t.quantiles[2]), "\n")
cat("Bootstrap t 的 95% 置信区间: [", fmt(res.t$ci[1]), ", ",
    fmt(res.t$ci[2]), "]\n", sep = "")

## ---- 稳健性检查: 换随机种子 (change the seed) -----------------------------
## 该区间对随机种子较敏感, 因为 q_{0.975}(T^*) 由少数"se^* 极小"的退化样本决定
cat("\n稳健性: 换随机种子重算 (B = 1000, R = 100)\n")
for (s in 1:3) {
  v = boot.t.ci(dat.law, B = 1000, R = 100, statistic = tau.stat, seed = s)
  cat("  seed", s, ":", sprintf("[%.4f, %.4f]", v$ci[1], v$ci[2]),
      "   q(T*) = (", fmt(v$t.quantiles[1], 3), ",", fmt(v$t.quantiles[2], 3),
      ")\n")
}

## ---- 参考: 其它四种区间 (boot.ci) ----------------------------------------
## boot.ci(type = "stud") 需要统计量返回 c(估计, 方差), 这里用 delta 方法方差
stat.stud = function(d, i) {
  r = cor(d[i, 1], d[i, 2])
  c(r, (1 - r^2)^2 / (length(i) - 1))
}
set.seed(999)
obj = boot(dat.law, statistic = stat.stud, R = 2000)
cat("\n参考: boot.ci() 的 95% 区间 (B = 2000)\n")
print(boot.ci(obj, type = c("norm", "basic", "perc", "bca", "stud")))

## Fisher z 变换的解析区间, 作为量级上的参照
r0 = tau.hat
cat("参考: Fisher z 解析区间 [", fmt(tanh(atanh(r0) - z / sqrt(n1 - 3)), 4),
    ", ", fmt(tanh(atanh(r0) + z / sqrt(n1 - 3)), 4), "]\n", sep = "")

save_fig("fig_ch4ex3.jpeg", {
  hist(res.t$boot, prob = TRUE, breaks = 40, col = "grey85",
       main = "Bootstrap distribution of tau and bootstrap-t interval",
       xlab = expression(hat(tau)^"*"), xlim = range(res.t$ci, res.t$boot))
  abline(v = res.t$estimate, lwd = 2)
  abline(v = res.t$ci, col = "red", lty = 2, lwd = 2)
})

###############################################################################
##  结果汇总 (summary)
###############################################################################
line()
cat("结果汇总 Summary\n")
line()
cat("题1  tau_hat =", fmt(tau.hat),
    " | Jackknife 偏差 =", fmt(bias.jack),
    " | Jackknife SE =", fmt(se.jack), "\n")
cat("题2  lambda_hat =", fmt(lambda.hat, 6),
    " | Bootstrap 偏差 =", fmt(bias.boot, 6),
    " | Bootstrap SE =", fmt(se.boot, 6), "\n")
cat("      JAB: se(se_B) =", fmt(jab.se, 6), "\n")
cat("      theta = 1/lambda 的 95% 区间: Normal [", fmt(ci.norm[1], 3), ",",
    fmt(ci.norm[2], 3), "]  Percentile [", fmt(ci.perc[1], 3), ",",
    fmt(ci.perc[2], 3), "]  Basic [", fmt(ci.basic[1], 3), ",",
    fmt(ci.basic[2], 3), "]\n", sep = "")
cat("题3  tau 的 Bootstrap t 95% 区间 = [", fmt(res.t$ci[1]), ", ",
    fmt(res.t$ci[2]), "]\n", sep = "")
line()
