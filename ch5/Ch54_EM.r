####   EM算法   #######################################
## 多项分布参数的EM算法
x1 = 55
x2 = 18
x34 = 127

max.iter = 100
epsilon = 1e-8
htheta = NULL
htheta[1] = 0

for (t in 1:max.iter)
{
  hx3 = x34*htheta[t]/(htheta[t]+2)
  htheta[t+1] = (x2+hx3)/(x1+x2+hx3)
  if (abs(htheta[t+1]-htheta[t])<epsilon) break
}
print(htheta)


## 正态分布参数的EM算法
#生成数据
set.seed(1)
n = 1000
x = rnorm(n, mean = 2, sd = 2)

m = 600
sx = sum(x[1:m])
sx2 = sum(x[1:m]^2)

max.iter = 100
epsilon = 1e-8
hmu = rep(0, max.iter)
hsigma2 = rep(0, max.iter)
hmu[1] = 0
hsigma2[1] = 1

for (t in 1:max.iter)
{
  s1 = sx+(n - m)*hmu[t]
  s2 = sx2+(n - m)*(hmu[t]^2+hsigma2[t])
  hmu[t+1] = s1/n
  hsigma2[t+1] = s2/n-hmu[t+1]^2
  if(abs(hmu[t+1]-hmu[t])<epsilon
     & abs(hsigma2[t+1]-hsigma2[t])<epsilon) break
}
print(hmu)
print(hsigma2)


