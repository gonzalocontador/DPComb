###### replicate geometric examples on 4.1

##### type I error 
#### data generation


DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.2)),side = "left")
DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.5)),side = "left")
DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.8)),side = "left")
DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.2)),side = "right")
DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.5)),side = "right")
DPComb_tests(xs=data, x_support_probs=list(x_support=0:200, x_probs=dgeom(0:200,0.8)),side = "right")
 
pvcont5r5<-matrix(rep(0,5000), nrow = 1000)
pvcont1r5<-matrix(rep(0,5000), nrow = 1000)
pvcont01r5<-matrix(rep(0,5000), nrow = 1000)

pvcont5l5<-matrix(rep(0,5000), nrow = 1000)
pvcont1l5<-matrix(rep(0,5000), nrow = 1000)
pvcont01l5<-matrix(rep(0,5000), nrow = 1000)


for(w in 1:10000){
data<-rgeom(1000,0.5)
data[data>50]<-50
for(i in 1:1000){
  pvcont5l5[i,1]<-pvcont5l5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left")$pval<0.05)
  pvcont1l5[i,1]<-pvcont1l5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left")$pval<0.01)
  pvcont01l5[i,1]<-pvcont01l5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left")$pval<0.001)
  pvcont5r5[i,1]<-pvcont5r5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right")$pval<0.05)
  pvcont1r5[i,1]<-pvcont1r5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right")$pval<0.01)
  pvcont01r5[i,1]<-pvcont01r5[i,1]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right")$pval<0.001)
  
  pvcont5l5[i,2]<-pvcont5l5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "pearson")$pval<0.05)
  pvcont1l5[i,2]<-pvcont1l5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "pearson")$pval<0.01)
  pvcont01l5[i,2]<-pvcont01l5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "pearson")$pval<0.001)
  pvcont5r5[i,2]<-pvcont5r5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "pearson")$pval<0.05)
  pvcont1r5[i,2]<-pvcont1r5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "pearson")$pval<0.01)
  pvcont01r5[i,2]<-pvcont01r5[i,2]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "pearson")$pval<0.001)
  
  pvcont5l5[i,3]<-pvcont5l5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "stouffer")$pval<0.05)
  pvcont1l5[i,3]<-pvcont1l5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "stouffer")$pval<0.01)
  pvcont01l5[i,3]<-pvcont01l5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "stouffer")$pval<0.001)
  pvcont5r5[i,3]<-pvcont5r5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "stouffer")$pval<0.05)
  pvcont1r5[i,3]<-pvcont1r5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "stouffer")$pval<0.01)
  pvcont01r5[i,3]<-pvcont01r5[i,3]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "stouffer")$pval<0.001)

  pvcont5l5[i,4]<-pvcont5l5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "edgington")$pval<0.05)
  pvcont1l5[i,4]<-pvcont1l5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "edgington")$pval<0.01)
  pvcont01l5[i,4]<-pvcont01l5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "edgington")$pval<0.001)
  pvcont5r5[i,4]<-pvcont5r5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "edgington")$pval<0.05)
  pvcont1r5[i,4]<-pvcont1r5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "edgington")$pval<0.01)
  pvcont01r5[i,4]<-pvcont01r5[i,4]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "edgington")$pval<0.001)
  
  pvcont5l5[i,5]<-pvcont5l5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "george")$pval<0.05)
  pvcont1l5[i,5]<-pvcont1l5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "george")$pval<0.01)
  pvcont01l5[i,5]<-pvcont01l5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "george")$pval<0.001)
  pvcont5r5[i,5]<-pvcont5r5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "george")$pval<0.05)
  pvcont1r5[i,5]<-pvcont1r5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "george")$pval<0.01)
  pvcont01r5[i,5]<-pvcont01r5[i,5]+(DPComb_tests(xs=data[1:i], x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "george")$pval<0.001)
}
if(w%%100==0){print(w)}
}

pvcont5r5<-pvcont5r5/10000
pvcont1r5<-pvcont1r5/10000
pvcont01r5<-pvcont01r5/10000

pvcont5l5<-pvcont5l5/10000
pvcont1l5<-pvcont1l5/10000
pvcont01l5<-pvcont01l5/10000

#### plots

x2<-seq(4,100,8)
dfr<-data.frame(rep(1:100,5),c(pvcont5l5[,1],pvcont5l5[,2],pvcont5l5[,3],pvcont5l5[,4],pvcont5l5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p1<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(.03,.08)+geom_hline(yintercept=0.05,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste(" Left sided geometric p-values. Success probability =0.2, ", alpha, "=0.05.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p1+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont1l5[,1],pvcont1l5[,2],pvcont1l5[,3],pvcont1l5[,4],pvcont1l5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p2<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.03)+geom_hline(yintercept=0.01,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste(" Left sided geometric p-values. Success probability =0.2, ", alpha, "=0.01.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p2+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont01l5[,1],pvcont01l5[,2],pvcont01l5[,3],pvcont01l5[,4],pvcont01l5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p3<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.004)+geom_hline(yintercept=0.001,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste(" Left sided geometric p-values. Success probability =0.2, ", alpha, "=0.001.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p3+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont5r5[,1],pvcont5r5[,2],pvcont5r5[,3],pvcont5r5[,4],pvcont5r5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p1<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(.04,.06)+geom_hline(yintercept=0.05,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Right sided geometric p-values. Success probability =0.2, ", alpha, "=0.05.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p1+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont1r5[,1],pvcont1r5[,2],pvcont1r5[,3],pvcont1r5[,4],pvcont1r5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p2<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.0125)+geom_hline(yintercept=0.01,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Right sided geometric p-values. Success probability =0.2, ", alpha, "=0.01.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p2+theme(text = element_text(size=20))

dfr<-data.frame(rep(1:100,5),c(pvcont01r5[,1],pvcont01r5[,2],pvcont01r5[,3],pvcont01r5[,4],pvcont01r5[,5]),c(rep("Fisher",100), rep("Pearson",100), rep("Stouffer",100),rep("Edgington",100),rep("George",100)))
names(dfr)<-c("x","estimate","name")
p3<-ggplot(dfr, aes(x=x, y=estimate, group = name, colour = name)) + 
  geom_line(size = 0.5,show.legend = FALSE, aes(linetype=name))  +
  ylim(0,.002)+geom_hline(yintercept=0.001,color = "black") +
  labs(y ="Rejection ratio", x = "Combined p-values", title =  expression(paste("Right sided geometric p-values. Success probability =0.2, ", alpha, "=0.001.")), size = 50) +
  theme(plot.title = element_text(size=20), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15))+
  geom_point(data=subset(dfr,x %in% x2),aes(shape=name), size=3)+theme_bw()
p3+theme(text = element_text(size=20))

##### power analysis 
#### data generation
powl1<-matrix(rep(0,200*6), nrow = 6)
powl5<-matrix(rep(0,200*6), nrow = 6)
powr1<-matrix(rep(0,200*6), nrow = 6)
powr5<-matrix(rep(0,200*6), nrow = 6)



for(j in 1:40){
  q<-0.4+j/200
  for(w in 1:10000){
    X<-rgeom(1000,q)
    X[X>50]<-50
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left")$pval
    powl5[1,j]<-powl5[1,j]+(p<0.05)
    powl1[1,j]<-powl1[1,j]+(p<0.01)
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "pearson")$pval
    powl5[2,j]<-powl5[2,j]+(p<0.05)
    powl1[2,j]<-powl1[2,j]+(p<0.01)
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "stouffer")$pval
    powl5[3,j]<-powl5[3,j]+(p<0.05)
    powl1[3,j]<-powl1[3,j]+(p<0.01)
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "edgington")$pval
    powl5[4,j]<-powl5[4,j]+(p<0.05)
    powl1[4,j]<-powl1[4,j]+(p<0.01)
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "left",method = "george")$pval
    powl5[5,j]<-powl5[5,j]+(p<0.05)
    powl1[5,j]<-powl1[5,j]+(p<0.01)
    powl5[6,j]<-powl5[6,j]+(sum(X)>1073)
    powl1[6,j]<-powl1[6,j]+(sum(X)>1105)
    
   
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right")$pval
    powr5[1,j]<-powr5[1,j]+(p<0.05)
    powr1[1,j]<-powr1[1,j]+(p<0.01)
    p<-DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "pearson")$pval
    powr5[2,j]<-powr5[2,j]+(p<0.05)
    powr1[2,j]<-powr1[2,j]+(p<0.01)
    DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "stouffer")$pval
    powr5[3,j]<-powr5[3,j]+(p<0.05)
    powr1[3,j]<-powr1[3,j]+(p<0.01)
    DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "edgington")$pval
    powr5[4,j]<-powr5[4,j]+(p<0.05)
    powr1[4,j]<-powr1[4,j]+(p<0.01)
    DPComb_tests(xs=X, x_support_probs=list(x_support=0:50, x_probs=dgeom(0:50,0.5)),side = "right",method = "george")$pval
    powr5[5,j]<-powr5[5,j]+(p<0.05)
    powr1[5,j]<-powr1[5,j]+(p<0.01)
    powr5[6,j]<-powr5[6,j]+(sum(X)<927)
    powr1[6,j]<-powr1[6,j]+(sum(X)<897)
    
    print(paste(w,j)) ####remove after check
  }
  print(j)
}

powl1<-powl1/10000
powl5<-powl5/10000
powr1<-powr1/10000
powr5<-powr5/10000

x2<-20:30/50
dfr<-data.frame(rep(0.4+1:40/200,6),c(powl5[1,],powl5[2,],powl5[3,],powl5[4,],powl5[5,],powl5[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p1<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = "Geometric Parameter (success probability)", title =  expression(paste("Power with left alternative. Type I error ", alpha, "=0.05")), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=0), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(powl1[1,],powl1[2,],powl1[3,],powl1[4,],powl1[5,],powl1[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p2<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = "Geometric Parameter (success probability)", title =  expression(paste("Power with left alternative. Type I error ", alpha, "=0.01")), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=50), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(powr5[1,],powr5[2,],powr5[3,],powr5[4,],powr5[5,],powr5[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p3<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = "Geometric Parameter (success probability)", title =  expression(paste("Power with right alternative. Type I error ", alpha, "=0.05")), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=30), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()

dfr<-data.frame(rep(0.4+1:40/200,6),c(powr1[1,],powr1[2,],powr1[3,],powr1[4,],powr1[5,],powr1[6,]),c(rep("Fisher",40), rep("Pearson",40), rep("Stouffer",40),rep("Edgington",40),rep("George",40),rep("UMPU",40)))
names(dfr)<-c("lambda","power","name")
p4<-ggplot(dfr, aes(x=lambda, y=power, group = name, colour = name, shape = name)) + 
  geom_line(size = 0.5)  +
  labs(y ="Power", x = "Geometric Parameter (success probability)", title =  expression(paste("Power with right alternative. Type I error ", alpha, "=0.01")), size = 50, color= "Legend \n", shape="Legend \n")+
  theme(plot.title = element_text(size=30), axis.text.y = element_text(size=15), axis.text.x = element_text(angle = 90, size=15)) +
  geom_point(data=subset(dfr,lambda %in% x2), size=3)+theme_bw()