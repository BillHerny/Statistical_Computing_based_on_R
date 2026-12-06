## 一元优化法: optimize
jpeg("fig1.jpeg", height=1000, width=1000, quality = 100)
x=seq(2, 8, .001)
y=log(x+log(x))/(log(1+x))
plot(x, y, type = "l")
dev.off()
    
f=function(x)
{  
 log(x+log(x))/log(1+x)
}
optimize(f, lower=2, upper=8, maximum = TRUE)
    
