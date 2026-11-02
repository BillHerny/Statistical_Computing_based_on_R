### Ch3 课题实践：正态总体均值检验的 Monte Carlo 模拟
### 方法1 T1：sigma 已知的 z 检验   T1 = sqrt(n)(Xbar - mu0)/sigma0 ~ N(0,1) under H0
### 方法2 T2：用样本标准差 S 的 t 检验  T2 = sqrt(n)(Xbar - mu0)/S ~ t(n-1) under H0
### 对应课堂脚本 Ch33_Test.r（经验第一类错误率 + 经验功效）

## ============================================================
## (I) 两种检验方法的 I 型错误率（H0: mu = 0 为真）
## ============================================================
mu0    = 0
sigma0 = sqrt(2)          # sigma0^2 = 2
n      = 100              # 样本量
m      = 1000             # Monte Carlo 重复次数
alpha.vec = c(0.01, 0.05, 0.1)

ER1 = ER2 = numeric(length(alpha.vec))       # 经验 I 型错误率
SE1 = SE2 = numeric(length(alpha.vec))       # 对应的标准误

for (k in 1:length(alpha.vec))
{
  alpha = alpha.vec[k]
  set.seed(999)                             # 对每组参数设置种子

  zq = qnorm(1 - alpha/2)                   # z 检验临界值
  tq = qt(1 - alpha/2, df = n - 1)          # t 检验临界值

  e1 = e2 = numeric(m)                      # e=1 表示拒绝 H0
  for (i in 1:m)
  {
    ## Step 2: 从 N(mu0, sigma0^2) 生成 n 个样本
    x = rnorm(n, mean = mu0, sd = sigma0)

    ## Step 3: 计算两个检验统计量的观测值
    t1 = sqrt(n) * (mean(x) - mu0) / sigma0
    t2 = sqrt(n) * (mean(x) - mu0) / sd(x)

    ## Step 4: 判断是否落入拒绝域
    e1[i] = (abs(t1) >= zq)
    e2[i] = (abs(t2) >= tq)
  }

  ## Step 5: 经验 I 型错误率
  ER1[k] = mean(e1)
  ER2[k] = mean(e2)
  SE1[k] = sqrt(ER1[k] * (1 - ER1[k]) / m)
  SE2[k] = sqrt(ER2[k] * (1 - ER2[k]) / m)
}

cat("\n表1  I 型错误率 Monte Carlo 模拟结果 (m = 1000, n = 100, sigma0^2 = 2)\n")
tab1 = data.frame(alpha   = alpha.vec,
                  ER1     = round(ER1, 4),
                  ER1.se  = round(SE1, 4),
                  ER2     = round(ER2, 4),
                  ER2.se  = round(SE2, 4))
print(tab1, row.names = FALSE)

## ============================================================
## (II) 两种检验方法的经验功效（H1: mu = 0.3, 0.4, 0.5）
## ============================================================
## 补充的模拟步骤：
##   Step 2: 从 N(mu, sigma0^2) 生成 n 个简单随机样本 x1,...,xn；
##   Step 3: 计算两个检验统计量的观测值 t1, t2；
##   Step 4: |t1|>=z_{alpha/2} 则 power1=1，否则 0；
##           |t2|>=t_{alpha/2}(n-1) 则 power2=1，否则 0；
##   Step 5: 重复 Step 2-4 共 m=1000 次，取均值得到 POWER1, POWER2。

mu.vec = c(0.3, 0.4, 0.5)
alpha  = 0.05
zq     = qnorm(1 - alpha/2)
tq     = qt(1 - alpha/2, df = n - 1)

POWER1 = POWER2 = numeric(length(mu.vec))
PSE1   = PSE2   = numeric(length(mu.vec))

for (k in 1:length(mu.vec))
{
  mu = mu.vec[k]
  set.seed(999)                             # 对每组参数设置种子

  p1 = p2 = numeric(m)
  for (i in 1:m)
  {
    ## Step 2: 从 N(mu, sigma0^2) 生成样本
    x = rnorm(n, mean = mu, sd = sigma0)

    ## Step 3: 计算检验统计量
    t1 = sqrt(n) * (mean(x) - mu0) / sigma0
    t2 = sqrt(n) * (mean(x) - mu0) / sd(x)

    ## Step 4: 判断是否拒绝 H0
    p1[i] = (abs(t1) >= zq)
    p2[i] = (abs(t2) >= tq)
  }

  ## Step 5: 经验功效
  POWER1[k] = mean(p1)
  POWER2[k] = mean(p2)
  PSE1[k]   = sqrt(POWER1[k] * (1 - POWER1[k]) / m)
  PSE2[k]   = sqrt(POWER2[k] * (1 - POWER2[k]) / m)
}

## 理论功效（作为参考）：非中心参数 delta = sqrt(n)(mu-mu0)/sigma0
delta = sqrt(n) * (mu.vec - mu0) / sigma0
power1.theory = pnorm(-zq - delta) + 1 - pnorm(zq - delta)
power2.theory = pt(-tq, df = n - 1, ncp = delta) +
                1 - pt(tq, df = n - 1, ncp = delta)

cat("\n表2  两种检验方法检验功效比较 (alpha = 0.05, m = 1000, n = 100)\n")
tab2 = data.frame(mu           = mu.vec,
                  POWER1       = round(POWER1, 4),
                  POWER1.se    = round(PSE1, 4),
                  POWER2       = round(POWER2, 4),
                  POWER2.se    = round(PSE2, 4),
                  POWER1.theory = round(power1.theory, 4),
                  POWER2.theory = round(power2.theory, 4))
print(tab2, row.names = FALSE)

## ============================================================
## 图：两种检验的经验功效曲线（网格 mu）
## ============================================================
mu.grid = seq(0, 0.6, by = 0.05)
pgrid1 = pgrid2 = numeric(length(mu.grid))

for (k in 1:length(mu.grid))
{
  set.seed(999)
  p1 = p2 = numeric(m)
  for (i in 1:m)
  {
    x  = rnorm(n, mean = mu.grid[k], sd = sigma0)
    t1 = sqrt(n) * (mean(x) - mu0) / sigma0
    t2 = sqrt(n) * (mean(x) - mu0) / sd(x)
    p1[i] = (abs(t1) >= zq)
    p2[i] = (abs(t2) >= tq)
  }
  pgrid1[k] = mean(p1)
  pgrid2[k] = mean(p2)
}

jpeg("fig_ch3_test.jpeg", height = 800, width = 1200, quality = 100)
plot(mu.grid, pgrid1, type = "b", pch = 19, ylim = c(0, 1),
     xlab = expression(mu), ylab = "power",
     main = "Empirical power: z test vs t test")
lines(mu.grid, pgrid2, type = "b", pch = 17, lty = 2, col = "red")
abline(h = alpha, lty = 3)
abline(v = mu0, lty = 3)
legend("bottomright", c("T1: z test", "T2: t test"),
       pch = c(19, 17), lty = c(1, 2), col = c("black", "red"))
dev.off()
