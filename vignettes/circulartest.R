###### replicate circular data example on 4.2

##### type I error 
#### data generation
N<-11 #11 or 199 for the examples in 4.2, any odd number works


 
pvcont5<-matrix(rep(0,500), nrow = 100)
pvcont1<-matrix(rep(0,500), nrow = 100)
pvcont05<-matrix(rep(0,500), nrow = 100)
pvcont01<-matrix(rep(0,500), nrow = 100)



for(w in 1:10000){
  data<-sample(1:N,100,replace = TRUE)
  pvals<-(2*pmin(data,N-data)+1)/N
  psupport<-sort(unique((2*pmin(1:N,N-1:N)+1)/N))
for(i in 1:100){
  pvcont5[i,1]<-pvcont5[i,1]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport)$pval<0.05)
  pvcont1[i,1]<-pvcont1[i,1]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport)$pval<0.01)
  pvcont05[i,1]<-pvcont05[i,1]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport)$pval<0.001)
  pvcont01[i,1]<-pvcont01[i,1]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport)$pval<0.05)

  pvcont5[i,2]<-pvcont5[i,2]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "pearson")$pval<0.05)
  pvcont1[i,2]<-pvcont1[i,2]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "pearson")$pval<0.01)
  pvcont05[i,2]<-pvcont05[i,2]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "pearson")$pval<0.001)
  pvcont01[i,2]<-pvcont01[i,2]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "pearson")$pval<0.05)

  pvcont5[i,3]<-pvcont5[i,3]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "stouffer")$pval<0.05)
  pvcont1[i,3]<-pvcont1[i,3]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "stouffer")$pval<0.01)
  pvcont05[i,3]<-pvcont05[i,3]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "stouffer")$pval<0.001)
  pvcont01[i,3]<-pvcont01[i,3]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "stouffer")$pval<0.05)

  pvcont5[i,4]<-pvcont5[i,4]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "edgington")$pval<0.05)
  pvcont1[i,4]<-pvcont1[i,4]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "edgington")$pval<0.01)
  pvcont05[i,4]<-pvcont05[i,4]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "edgington")$pval<0.001)
  pvcont01[i,4]<-pvcont01[i,4]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "edgington")$pval<0.05)

  pvcont5[i,5]<-pvcont5[i,5]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "george")$pval<0.05)
  pvcont1[i,5]<-pvcont1[i,5]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "george")$pval<0.01)
  pvcont05[i,5]<-pvcont05[i,5]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "george")$pval<0.001)
  pvcont01[i,5]<-pvcont01[i,5]+(DPComb_tests(ps=(2*pmin(data[1:i],N-data[1:i])+1)/N, p_supports = psupport,method = "george")$pval<0.05)
}
if(w%%100==0){print(w)}
}

pvcont01<-pvcont01/10000
pvcont5<-pvcont5/10000
pvcont1<-pvcont1/10000
pvcont05<-pvcont05/10000

#### plots

x2<-seq(4,100,8)
dfr<-data.frame(rep(1:100,5),c(pvcont5[,1],pvcont5[,2],pvcont5[,3],pvcont5[,4],pvcont5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p1<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(.03,.08)+geom_hline(yintercept=0.05,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Circular p-values. ", alpha, "=0.05. N= ",N)), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p1+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont1[,1],pvcont1[,2],pvcont1[,3],pvcont1[,4],pvcont1[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p2<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.03)+geom_hline(yintercept=0.01,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Circular p-values. ", alpha, "=0.01. N= ",N)), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p2+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont05[,1],pvcont05[,2],pvcont05[,3],pvcont05[,4],pvcont05[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p3<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.004)+geom_hline(yintercept=0.001,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Circular p-values. ", alpha, "=0.005. N= ",N)), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p3+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont01[,1],pvcont01[,2],pvcont01[,3],pvcont01[,4],pvcont01[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p4<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(.04,.06)+geom_hline(yintercept=0.05,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Circular p-values. ", alpha, "=0.001. N= ",N)), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p4+theme(text = element_text(size=20))


##### power analysis 
#### data generation
pow1<-matrix(rep(0,200*5), nrow = 5)
pow5<-matrix(rep(0,200*5), nrow = 5)
pow01<-matrix(rep(0,200*5), nrow = 5)
pow05<-matrix(rep(0,200*5), nrow = 5)

psupport<-sort(unique((2*pmin(1:N,N-1:N)+1)/N))

for(j in 1:200){
  lam<-j/1000
  probssample<-exp(-lam*pmin(1:N,N-1:N))
  for(w in 1:10000){
    data<-sample(1:N,100,replace = TRUE, prob=probssample)
    pvals<-(2*pmin(data,N-data)+1)/N
    p<-DPComb_tests(ps=pvals, p_supports = psupport)$pval
    pow5[1,j]<-pow5[1,j]+(p<0.05)
    pow1[1,j]<-pow1[1,j]+(p<0.01)
    pow05[1,j]<-pow05[1,j]+(p<0.005)
    pow01[1,j]<-pow01[1,j]+(p<0.001)
    p<-DPComb_tests(ps=pvals, p_supports = psupport, method = "pearson")$pval
    pow5[2,j]<-pow5[2,j]+(p<0.05)
    pow1[2,j]<-pow1[2,j]+(p<0.01)
    pow05[2,j]<-pow05[2,j]+(p<0.005)
    pow01[2,j]<-pow01[2,j]+(p<0.001)
    DPComb_tests(ps=pvals, p_supports = psupport,method = "stouffer")$pval
    pow5[3,j]<-pow5[3,j]+(p<0.05)
    pow1[3,j]<-pow1[3,j]+(p<0.01)
    pow05[3,j]<-pow05[3,j]+(p<0.005)
    pow01[3,j]<-pow01[3,j]+(p<0.001)
    p<-DPComb_tests(ps=pvals, p_supports = psupport,method = "edgington")$pval
    pow5[4,j]<-pow5[4,j]+(p<0.05)
    pow1[4,j]<-pow1[4,j]+(p<0.01)
    pow05[4,j]<-pow05[4,j]+(p<0.005)
    pow01[4,j]<-pow01[4,j]+(p<0.001)
    p<-DPComb_tests(ps=pvals, p_supports = psupport,method = "george")$pval
    pow5[5,j]<-pow5[5,j]+(p<0.05)
    pow1[5,j]<-pow1[5,j]+(p<0.01)
    pow05[5,j]<-pow05[5,j]+(p<0.005)
    pow01[5,j]<-pow01[5,j]+(p<0.001)

    print(paste(w,j)) ####remove after check
  }
  print(j)
}

pow1<-pow1/10000
pow5<-pow5/10000
pow01<-pow01/10000
pow05<-pow05/10000

x2<-20:30/50
dfr<-data.frame(rep(0.4+1:40/200,6),c(pow5[1,],pow5[2,],pow5[3,],pow5[4,],pow5[5,],pow5[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p1<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = expression(lambda), title =  expression(paste("Power for ", expression(lambda), ". Type I error ", alpha, "=0.05. N=",N)), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=0), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(pow1[1,],pow1[2,],pow1[3,],pow1[4,],pow1[5,],pow1[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p2<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = expression(lambda), title =  expression(paste("Power for ", expression(lambda), ". Type I error ", alpha, "=0.01. N=",N)), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=50), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(pow05[1,],pow05[2,],pow05[3,],pow05[4,],pow05[5,],pow05[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p3<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = expression(lambda), title =  expression(paste("Power for ", expression(lambda), ". Type I error ", alpha, "=0.005. N=",N)), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=30), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(pow01[1,],pow01[2,],pow01[3,],pow01[4,],pow01[5,],pow01[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p4<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = expression(lambda), title =  expression(paste("Power for ", expression(lambda), ". Type I error ", alpha, "=0.001. N=",N)), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=30), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()