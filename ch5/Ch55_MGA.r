##  动量梯度下降法     
MGA.itera=function(beta.step1, v.step1, gamma, alpha, mydata)
{
  ########## Input ##############
  ## beta.step1 = the m-th step beta
  ## v.step1    = the m-th step v
  ## gamma      = moment
  ## alpha      = step
  ## mydata     = observed data
  ######### Output ##############
  ## beta.step2 = the (m+1)-th step beta  
  ## v.step2    = the (m+1)_th step v
  ###########################################################
  grad=Gradient(beta.step1, full.data, cova.ind)
  v.step2 = gamma * v.step1 + alpha * grad    
  beta.step2 = beta.step1 - v.step2

  return(list(v.step2=v.step2, beta.step2=beta.step2))
}

MGA.estimate=function(beta.initial, v.initial, gamma, alpha, mydata, iter.max, epsilon)
{
  ########## Input ##############
  ## beta.initial = the initial value for beta
  ## v.initial    = the initial value for v
  ## gamma        = moment
  ## alpha        = step
  ## full.data    = observed data
  ## iter.max     = the max times of iterative
  ## epsilon      = stop distance
  ######### Output ##############
  ## beta.initial = estimation by MGA Algorithm
  ## flag         = iteration flag (0 for algorithm converge)
  #############################################################
  flag=1
  for (iter in 1:iter.max) 
    {
      itera.est  = MGA.itera(beta.initial, v.initial, gamma, alpha, mydata)                    
      beta.est   = itera.est$beta.step2  
      v.est      = itera.est$v.step2
    
      d=sum(abs(beta.est-beta.initial))

      if(d <= epsilon) 
       {
         flag=0;break
       }
    
      beta.initial = beta.est
      v.initial    = v.est
    }
  return(list(beta.est=beta.initial, flag=flag, iter.num=iter))
}

