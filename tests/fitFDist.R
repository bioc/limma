library(limma)
options(warnPartialMatchArgs=TRUE,warnPartialMatchAttr=TRUE,warnPartialMatchDollar=TRUE,width=120)

set.seed(20261202)
n <- 20
df1 <- 2
s2 <- rchisq(20,df=5)
s2[n] <- 10000
x <- 1:n
fitFDistRobustly(s2,df1=df1)
fitFDistUnequalDF1(s2,df1=df1,robust=TRUE)
fitFDistUnequalDF1(s2,df1=df1,covariate=x,robust=TRUE,span=0.2)
