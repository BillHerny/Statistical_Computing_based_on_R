## Jackknife-after-bootstrap ################
data(patch, package = "bootstrap")
n = nrow(patch)
y = patch$y
z = patch$z

# step 1: run the bootstrap
B = 2000
indices = matrix(0, nrow = B, ncol = n)
theta.b = rep(0, B)
for (b in 1:B) 
{
  i = sample(1:n, size = n, replace = TRUE)
  indices[b, ] = i
  
  y = patch$y[i]
  z = patch$z[i]
  theta.b[b] = mean(y) / mean(z)
}

# step 2: jackknife-after-bootstrap to estimate se of se
se.jack = rep(0, n)
for (i in 1:n) 
{
  #in i-th replicate omit all samples with x[i]
  keep = (1:B)[apply(indices, 1, FUN = function(k) {!any(k == i)})]
  se.jack[i] = sd(theta.b[keep])
}

# step3: esimtate se and se of se
se.boot=sd(theta.b)
jab.se=((n-1)/sqrt(n))*sd(se.jack)
print(c(se.boot, jab.se))

