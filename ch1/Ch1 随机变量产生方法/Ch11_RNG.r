## 例: R中的随机数生成器 / Example: Random number generators in R
# The following are R's "random number generation" functions, which produce random numbers.
# 下面这些是 R 的"随机数生成"函数，用来产生随机数。
# In R, the names of random-number functions all start with the letter r (random).
# R 里跟随机数有关的函数名都以字母 r（random，随机）开头。

runif(100)
# runif(n): generate n uniform random numbers in [0, 1).
# runif(n)：产生 n 个 [0, 1) 之间的"均匀分布"随机数。
# Uniform distribution = every number in the interval is equally likely to appear.
# 均匀分布 = 区间内每个数出现的机会一样大。
# Here 100 means "generate 100 random numbers".
# 这里 100 表示"要生成 100 个随机数"。
# Tip: the first number inside the parentheses often means "how many to generate".
# 提醒：R 里函数括号里填的第一个数，往往代表"生成多少个"。

runif(100, 2, 10)
# runif(n, min, max): you can specify the minimum and maximum inside the parentheses.
# runif(n, min, max)：可以在括号里指定最小值和最大值。
# This generates 100 uniform random numbers in [2, 10).
# 这里产生 100 个 [2, 10) 之间的均匀分布随机数。
# min=2 is the minimum, max=10 is the maximum (10 is not included; the interval is left-closed, right-open).
# min=2 是最小值，max=10 是最大值（10 取不到，区间是左闭右开）。

set.seed(222)
# set.seed(number) = set the "random seed".
# set.seed(数字) = 设置"随机种子"。
# Random numbers are actually "pseudo-random numbers", produced by a fixed formula.
# 随机数其实是"伪随机数"，是用一个固定的公式算出来的。
# As long as you use the same seed, the random numbers will repeat exactly.
# 只要设了同一个种子，后面产生的随机数就能"一模一样地重复"。
# Purpose: let others reproduce your experimental results with the same seed.
# 作用：让别人用同一个种子，就能复现你的实验结果。

runif(10)
# Because the seed 222 was set above, the result here is the same every time you run it.
# 因为上面设了种子 222，所以这里每次运行结果都一样。
# If you remove set.seed(222), the result of runif(10) will change every run.
# 如果删掉 set.seed(222)，那每次运行 runif(10) 结果都会变。

rbinom(50, size=1, prob=0.5)
# rbinom(n, size, prob) = generate random numbers from the "binomial distribution".
# rbinom(n, size, prob) = 产生"二项分布"的随机数。
# n=50: generate 50 numbers in total.
# n=50：一共产生 50 个数。
# size=1: each number is like doing 1 trial (i.e. "flipping a coin once").
# size=1：每个数相当于做 1 次实验（也就是"抛一次硬币"）。
# prob=0.5: the probability of "success" in each trial is 0.5 (like a fair coin).
# prob=0.5：每次实验"成功"的概率是 0.5（相当于公平硬币）。
# The result is 50 values of 0 or 1 (0=failure, 1=success), which is the "Bernoulli distribution".
# 结果就是 50 个 0 或 1（0=失败，1=成功），也就是"伯努利分布"。

rexp(100, rate=0.2)
# rexp(n, rate) = generate random numbers from the "exponential distribution".
# rexp(n, rate) = 产生"指数分布"的随机数。
# n=100: generate 100 numbers.
# n=100：产生 100 个数。
# rate=0.2: the "rate" parameter of the exponential distribution; larger rate tends to give smaller values.
# rate=0.2：指数分布的"率"参数，rate 越大，产生的小数值往往越小。

rnorm(100, mean=0, sd=0.5)
# rnorm(n, mean, sd) = generate random numbers from the "normal distribution" (bell-shaped curve).
# rnorm(n, mean, sd) = 产生"正态分布"（钟形曲线）的随机数。
# n=100: generate 100 numbers.
# n=100：产生 100 个数。
# mean=0: the mean (center of the distribution) is 0.
# mean=0：均值（分布的中心位置）是 0。
# sd=0.5: the standard deviation is 0.5; a larger sd makes the data more spread out ("fatter").
# sd=0.5：标准差是 0.5，sd 越大，数据越分散、越"胖"。


## 例: sample函数 / Example: the sample function
# sample = draw a sample from a set of items (like drawing lots from a box).
# sample = 从一串东西里"抽样"（比如从盒子里抽签）。

sample(0:1, size=10, replace=TRUE)
# sample(x, size, replace) = draw size items from x.
# sample(x, size, replace) = 从 x 里抽 size 个。
# x=0:1 means the two numbers 0 and 1.
# x=0:1 表示数字 0 和 1 两个数。
# size=10: draw 10 items.
# size=10：抽 10 个。
# replace=TRUE: sampling with replacement (put it back after drawing, so you may get duplicates).
# replace=TRUE：有放回（抽出来后放回去，所以可能抽到重复的数）。
# The result is 10 values of 0 or 1, similar to the coin-flipping above.
# 结果就是 10 个 0 或 1，效果和上面的抛硬币类似。

x=sample(1:3, size=100, replace=TRUE, prob=c(0.2,0.3,0.5))
# Store the sampling result into variable x.
# 把抽样结果存进变量 x 里。
# x=1:3: draw from the numbers 1, 2, 3.
# x=1:3：从数字 1、2、3 里抽。
# size=100: draw 100 times.
# size=100：抽 100 次。
# replace=TRUE: sampling with replacement.
# replace=TRUE：有放回。
# prob=c(0.2,0.3,0.5): specify probabilities; the chance of drawing 1 is 0.2, 2 is 0.3, 3 is 0.5.
# prob=c(0.2,0.3,0.5)：指定概率，抽到 1 的概率 0.2、2 的概率 0.3、3 的概率 0.5。
# Note: these three probabilities add up to exactly 1.
# 注意：这三个概率加起来刚好等于 1。

x
# Typing x alone shows what is stored in this variable (the 100 numbers drawn just now).
# 单独输入 x，就是查看这个变量里存了什么（即刚才抽到的 100 个数）。

table(x)
# table() = count the "frequencies".
# table() = 统计"频数"。
# That is, count how many times each of 1, 2, 3 appears.
# 也就是数一数：1、2、3 各出现了多少次。

prop.table(table(x))
# prop.table() = convert the frequencies into "proportions/frequencies".
# prop.table() = 把频数转成"比例/频率"。
# That is, the proportion of each number among all values, which is usually close to 0.2, 0.3, 0.5.
# 即每个数字占全部的比例，结果一般会接近设定的 0.2、0.3、0.5。

sample(letters)
# letters is a built-in vector of lowercase letters a,b,c,...,z in R.
# letters 是 R 自带的一串小写字母 a,b,c,...,z。
# Without size, it shuffles the order of all letters (with no duplicates).
# 这里没写 size，默认会"打乱"所有字母的顺序（且不重复）。
# This is like shuffling a deck of cards and rearranging them.
# 相当于把一副牌洗乱后重新排列。

airquality
# airquality is a built-in "data frame" (a table) in R.
# airquality 是 R 自带的一个"数据框"（表格数据）。
# It contains the air quality data of New York from May to September, 1973.
# 里面是纽约 1973 年 5 到 9 月的空气质量数据。
# Just typing its name prints all the data in the table.
# 直接输入名字，就会把这个表格里的所有数据都打印出来。

subset = sample(1:nrow(airquality), size=50)
# Draw a sample of 50 rows from the data.
# 从数据里随机抽 50 行的样本。
# nrow(airquality) = how many rows this table has.
# nrow(airquality) = 这个表格一共有多少行。
# sample(1:nrow(...), size=50) = randomly draw 50 row numbers from row 1 to the total number of rows.
# sample(1:nrow(...), size=50) = 从第 1 行到总行数中，随机抽 50 个行号。
# The result is stored in subset (here subset holds the "drawn row numbers").
# 结果存到 subset（这里 subset 存的是"抽出来的行号"）。

mysample = airquality[subset, ]
# Use the drawn row numbers to "pick rows", obtaining a random sub-sample.
# 用抽到的行号去"挑行"，得到一个随机子样本。
# The syntax "table[row_numbers, ]" takes all columns of those rows.
# 写法"表格[行号, ]"表示取这些行的所有列。
# The result is stored in mysample, which is a 50-row random sample of the original data.
# 结果存到 mysample，就是原数据的 50 行随机样本。

print(mysample)
# print() = print out mysample, so you can see the result.
# print() = 把 mysample 打印出来，方便查看结果。
