#This file contains temporary codes for testing relevant functions in the package
#It is for development use, not included in the package (as it is included in .Rbuildignore)
#Created by ZWu, Feb 8, 2025.

#Gonzalo's code
source("/Users/zheyangwu/ResearchProj/Combine_Discrete_P/Comb_Discrete_Ps/code/othercalibrations.R")
#Shuaichuan's code
source("/Users/zheyangwu/ResearchProj/Combine_Discrete_P/Comb_Discrete_Ps/code/func_cal_sn_p_v2.R")
#New functions
source("/Users/zheyangwu/ResearchProj/Combine_Discrete_P/Comb_Discrete_Ps/code/Packages/DPComb/R/calcu_adjZ.R")
source("/Users/zheyangwu/ResearchProj/Combine_Discrete_P/Comb_Discrete_Ps/code/Packages/DPComb/R/distn_process.R")
source("/Users/zheyangwu/ResearchProj/Combine_Discrete_P/Comb_Discrete_Ps/code/Packages/DPComb/R/DPComb_Functions.R")


### ==== ==== ==== Test for DPComb_tests ==== ==== ==== 

#Test DPComb_tests
#Example 1: p-values from the same distribution
p_supports <- seq(0.01, 1, length.out = 100)
methods = c("fisher_mean", "fisher_median", "pearson", "george", "stouffer", "edgington")

ps <- c(0.1, 0.2, 0.21, 0.35)
sapply(methods, function(m) DPComb_tests(ps=ps, p_supports=p_supports, method=m))

#Example 2: p-values from different distributions
p_supports1 <- seq(0.01, 1, length.out = 10)
p_supports2 <- seq(0.3, 1, length.out = 5)
p_supports3 <- seq(0.01, 1, length.out = 100)
p_supports <- list(p_supports1, p_supports2, p_supports3)
ps <- c(0.12, 0.475, 0.21)
sapply(methods, function(m) DPComb_tests(ps=ps, p_supports=p_supports, method=m))

#Example 3: input xs and x_support_probs from the same distribution
xs <- c(0, 1, 2)
x_support_probs <- list(x_supports = 0:5, x_prob = dbinom(0:5, size = 5, prob = 0.1))
sapply(methods, function(m) DPComb_tests(xs=xs, x_support_probs=x_support_probs, side="two", method=m))

#Example 4: input xs and x_support_probs from different distributions
xs <- c(0, 1, 2)
x_supports <- list(0:5, 0:5, 0:5)
x_probs <- list(dbinom(0:5, size = 5, prob = 0.1), dbinom(0:5, size = 5, prob = 0.2), dbinom(0:5, size = 5, prob = 0.3))
x_support_probs <- lapply(1:length(x_supports), function(i) list(x_support = x_supports[[i]], x_prob = x_probs[[i]]))
sapply(methods, function(m) DPComb_tests(xs=xs, x_support_probs=x_support_probs, side="two", method=m))
sapply(methods, function(m) DPComb_tests(xs=xs, x_support_probs=x_support_probs, side="right", method=m))

#Different length of x_supports and x_probs
# Expected error: "Error in x_probs[[i]] : subscript out of bounds"
xs <- c(0, 1, 2)
x_supports <- list(0:5, 0:5, 0:5)
x_probs <- list(dbinom(0:5, size = 5, prob = 0.1), dbinom(0:5, size = 5, prob = 0.2))
x_support_probs <- lapply(1:length(x_supports), function(i) list(x_support = x_supports[[i]], x_prob = x_probs[[i]]))

#Example 5: input xs and x_distn_params from the same distribution
xs <- c(0, 1, 2)
x_distn_params <- list(distn = "binom", size = 5, prob = 0.1)
sapply(methods, function(m) DPComb_tests(xs=xs, x_distn_params=x_distn_params, side="two", method=m))

#Example 6: input xs and x_distn_params from different distributions
xs <- c(0, 1, 2)
x_distn_params <- list(list(distn = "binom", size = 5, prob = 0.1), list(distn = "binom", size = 5, prob = 0.2), list(distn = "binom", size = 5, prob = 0.3))
sapply(methods, function(m) DPComb_tests(xs=xs, x_distn_params=x_distn_params, side="two", method=m))
sapply(methods, function(m) DPComb_tests(xs=xs, x_distn_params=x_distn_params, side="right", method=m))

#Example 7: input xs and x_distn_params from different types of distributions: binomial, poisson, and hypergeometric
xs <- c(0, 1, 2)
x_distn_params <- list(list(distn = "binom", size = 5, prob = 0.1), list(distn = "pois", lambda = 5), list(distn = "hyper", m = 10, n = 5, k = 3))
sapply(methods, function(m) DPComb_tests(xs=xs, x_distn_params=x_distn_params, side="two", method=m))



### ==== ==== ==== Test for distn_to_x_support_probs ==== ==== ====
distn_params <- list(distn = "binom", size = 5, prob = 0.1)
distn_to_x_support_probs(distn_params)
distn_to_x_support_probs(distn_params, 2) #replicate 2 times

distn_params <- list(distn = "pois", lambda = 100)
distn_to_x_support_probs(distn_params)

distn_params <- list(distn = "hyper", m = 10, n = 5, k = 3)
distn_to_x_support_probs(distn_params)

#Test for noncenhypergeom
distn_params <- list(distn = "noncenhypergeom", n1 = 10, n2 = 5, m1 = 3, psi = 1)
distn_to_x_support_probs(distn_params) #same as the hypergeometric distribution when psi = 1
distn_params <- list(distn = "noncenhypergeom", n1 = 10, n2 = 5, m1 = 3, psi = 0.5)
distn_to_x_support_probs(distn_params) #smaller psi make higher prob for smaller values
distn_params <- list(distn = "noncenhypergeom", n1 = 10, n2 = 5, m1 = 3, psi = 2)
distn_to_x_support_probs(distn_params) #smaller psi make smaller prob for smaller values

#Test for nbinom
distn_params <- list(distn = "nbinom", size = 5, prob = 0.1)
distn_to_x_support_probs(distn_params)

#Test for geom
distn_params <- list(distn = "geom", prob = 0.1)
distn_to_x_support_probs(distn_params)

##hyper vs. noncenhypergeom
m = 100; #ncase / nwhite
n = 5;  #ncontr / nblack
k = 3; #nmutai / ndraw
support_i = seq(max(0, k - n), min(k, m)) #analogous to line 52
dhyper(support_i, m = m, n = n, k = k) #This should be used in line 56 for consistency. Meaning: # of 

n1 = 100
n2 = 5
m1 = 3
support_i <- seq(max(0, m1 - n2), min(m1, n1))
unlist(lapply(support_i, function(s) MCMCpack::dnoncenhypergeom(s, n1=n1, n2=n2, m1=m1, psi=1)))


### ==== ==== ==== Test for computeZmoment ==== ==== ==== 
methods = c("fisher_mean", "fisher_median", "pearson", "george", "stouffer", "edgington")

p_support <- c(0.1, 0.2, 0.5, 1)
sapply(methods, function(m) computeZmoment(p_support, m))

p_support  <- pbinom(0:1000, size = 1000, prob = 0.1)
sapply(methods, function(m) computeZmoment(p_support, m))

p_support  <- pbinom(0:100000, size = 100000, prob = 0.7)
sapply(methods, function(m) computeZmoment(p_support, m))

#very close to Gonzalo's results
varfisher(p_support)
varpearson(p_support)
vargeorge(p_support)
varstouffer(p_support)
varedgington(p_support)

#!!!Following have some trouble in calculating for p_support  <- pbinom(0:100000, size = 100000, prob = 0.7)
fisher_adj_moments(p_support, type = "mean") #
fisher_adj_moments(p_support, type = "median")
pearson_adj_moments(p_support)
george_adj_moments(p_support) #some trouble in calculating for p_support  <- pbinom(0:1000, size = 1000, prob = 0.1)
stouffer_adj_moments(p_support)
edgington_adj_moments(p_support)

### ==== ==== ==== Test for adjZ_moments ==== ==== ====
p_support <- seq(0.01, 1, length.out = 100)
sapply(methods, function(m) adjZ_moments(p_support[10], p_support, m))

p_support  <- pbinom(0:100000, size = 100000, prob = 0.7)
sapply(methods, function(m) adjZ_moments(p_support[50000], p_support, m))

fishercalc(p_support[10], p_support)
pearsoncalc(p_support[10], p_support)
stouffercalc(p_support[10], p_support)
edgingtoncalc(p_support[10], p_support)

fisher_adj(p_support[10], p_support, type = "mean")
fisher_adj(p_support[10], p_support, type = "median")
pearson_adj(p_support[10], p_support)
george_adj(p_support[10], p_support)
stouffer_adj(p_support[10], p_support)
edgington_adj(p_support[10], p_support)


### ==== ==== ==== Test for convert_x_to_p ==== ==== ====

n=100000
x_support =0:n
x_prob = dbinom(x_support, size = n, prob = 0.7)
result = convert_x_to_p(3, x_support, x_prob, side = "left")
