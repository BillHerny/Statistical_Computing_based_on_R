###############################################################################
##  动量梯度法 MGA (Momentum Gradient Algorithm)
##  ---------------------------------------------------------------------------
##  普通梯度下降:      beta_{m+1} = beta_m - alpha * grad(beta_m)      (1)
##  带动量的梯度下降:  v_{m+1}    = gamma * v_m + alpha * grad(beta_m)  (2a)
##                     beta_{m+1} = beta_m     - v_{m+1}               (2b)
##
##  各符号含义:
##    beta : 待估参数向量(可以有多维)
##    grad : 目标函数的梯度向量 grad(beta) = d/dbeta f(beta)
##    alpha: 步长(学习率), 太大会震荡/发散, 太小则收敛极慢
##    gamma: 动量系数, 常取 0.9 左右(0 <= gamma < 1)
##    v    : "速度"向量, 累积了历史梯度信息
##
##  为什么要加动量:
##    (2a) 把 v 看成一阶滤波, 展开可得
##         v_{m+1} = alpha * sum_{k<=m} gamma^{m-k} * grad(beta_k),
##    即对历史梯度做指数加权平均.
##      - 在梯度方向"一直相同"的平缓方向上, 速度会不断累积 => 加速前进;
##      - 在梯度方向"来回变号"的陡峭方向上, 正负项相互抵消 => 抑制震荡.
##    因此动量法在病态(条件数大)的问题上比普通梯度法快得多.
##
##  两点实现细节(按本文件代码):
##   1) 更新的式子是 beta_{m+1} = beta_m - alpha*grad - gamma*v_m,
##      符号为"减", 因而是"下降"算法:
##      Gradient() 应返回"要最小化的目标函数"(如负对数似然)的梯度.
##      若要最大化对数似然, 要么让 Gradient() 返回 -grad, 要么把减号改成加号.
##   2) 本文件只是"框架代码":
##      - MGA.itera 的形参 mydata 并未被使用, 函数体里用的是全局变量
##        full.data 与 cova.ind;
##      - 被调用的 Gradient() 也没有在本文件中定义.
##      实际运行时需要先自己定义 Gradient(), 并在全局环境准备好
##      full.data / cova.ind, 否则会报 "object not found".
##      下面是按本框架补全时的写法(仅作说明, 不参与运行):
##
##        ## Gradient(beta, data, cova.ind) 返回负对数似然的梯度
##        ## Gradient = function(beta, dat, idx) { ...; return(g) }
##        ## full.data = mydata; cova.ind = idx
##        ## fit = MGA.estimate(beta0, v0, gamma=0.9, alpha=0.01,
##        ##                    mydata=full.data, iter.max=1000, epsilon=1e-6)
###############################################################################


## ===========================================================================
## (1) 单步迭代: 由第 m 步的 (beta, v) 算出第 m+1 步的 (beta, v)
## ===========================================================================
MGA.itera=function(beta.step1, v.step1, gamma, alpha, mydata)
{
  ########## Input ##############
  ## beta.step1 = the m-th step beta     第 m 步的参数
  ## v.step1    = the m-th step v        第 m 步的速度
  ## gamma      = moment                 动量系数
  ## alpha      = step                   步长
  ## mydata     = observed data          观测数据(本实现未使用, 见文件头说明)
  ######### Output ##############
  ## beta.step2 = the (m+1)-th step beta  第 m+1 步的参数
  ## v.step2    = the (m+1)_th step v     第 m+1 步的速度
  ###########################################################
  ## 当前点的梯度 (Gradient 需另行定义)
  ## 注意: 这里用的是全局的 full.data 与 cova.ind, 而不是形参 mydata
  grad=Gradient(beta.step1, full.data, cova.ind)

  ## (2a) 速度更新: 旧速度衰减 gamma, 再叠加当前梯度 alpha*grad
  v.step2 = gamma * v.step1 + alpha * grad

  ## (2b) 参数更新: 沿速度方向前进(负号 => 下降方向)
  beta.step2 = beta.step1 - v.step2

  return(list(v.step2=v.step2, beta.step2=beta.step2))
}


## ===========================================================================
## (2) 外层循环: 反复调用单步迭代, 直到参数变化足够小
## ===========================================================================
MGA.estimate=function(beta.initial, v.initial, gamma, alpha, mydata, iter.max, epsilon)
{
  ########## Input ##############
  ## beta.initial = the initial value for beta   参数初值
  ## v.initial    = the initial value for v      速度初值(通常取 0)
  ## gamma        = moment                       动量系数
  ## alpha        = step                         步长
  ## full.data    = observed data                观测数据
  ## iter.max     = the max times of iterative   最大迭代次数
  ## epsilon      = stop distance                收敛阈值
  ######### Output ##############
  ## beta.initial = estimation by MGA Algorithm  估计结果
  ## flag         = iteration flag (0 for algorithm converge)  0 表示收敛
  #############################################################
  flag=1                                   # 先假定"未收敛"; 收敛时置 0
  for (iter in 1:iter.max)
    {
      ## 走一步
      itera.est  = MGA.itera(beta.initial, v.initial, gamma, alpha, mydata)
      beta.est   = itera.est$beta.step2    # 新的参数
      v.est      = itera.est$v.step2       # 新的速度

      ## 停止准则: 参数变化的 L1 距离 sum|beta_new - beta_old| <= epsilon
      ## (也可以用 L2 范数 sqrt(sum(diff^2)) 或梯度的范数)
      d=sum(abs(beta.est-beta.initial))

      if(d <= epsilon)
       {
         flag=0;break                       # 收敛, 跳出循环
       }

      ## 未收敛则继续: 把新值作为下一步的旧值
      beta.initial = beta.est
      v.initial    = v.est
    }
  ## 注意: 因为是先 break 再赋值, 所以 break 时 beta.initial 仍是"上一步"的值,
  ##       返回的 beta.est 严格说比最后一次算出的 beta.est 慢一步
  ##       (d 已 <= epsilon, 两者差别可忽略; 若要求严格, 可改为 return(beta.est)).
  ## 另: 若 iter.max = 0, 循环体不执行, 变量 iter 不存在会导致返回时报错.
  return(list(beta.est=beta.initial, flag=flag, iter.num=iter))
}


## ===========================================================================
## 说明: 本文件只做函数定义, 不产生数值结果.
##       若想真正跑起来, 需要先准备 Gradient() 与 full.data/cova.ind
##       (参见文件头注释里的补全写法).
## ===========================================================================

