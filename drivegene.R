setwd('C:\\')
getwd()
library(igraph)
load("BRCA.RData")
load("PPI_Adj_BRCA.RData")


num_clusters <-4
set.seed(42)
cluster_assignment <- kmeans(feature, num_clusters,iter.max = 30)
cluster_result<- data.frame(GeneName = genename$V1, Cluster = cluster_assignment$cluster)
cluster_Matrix <- matrix(data=0,nrow=num_clusters,ncol=1)
for (i in 1:num_clusters) {
  cluster_nodes <- length(which(cluster_result[,2] == i))
  cluster_Matrix[i,1]<- cluster_nodes
}
group=list()
for(i in 1:num_clusters)
{
  com_i=cluster_result[which(cluster_result[,2]==i),1]
  group[[i]]=cbind(Gene=com_i)
}
mul_gene_list <- as.data.frame(matrix(0, nrow =nrow(AdjMatrix), ncol = 2))
mul_gene_list[, 1] <- 1:nrow(AdjMatrix)
name <-rownames(AdjMatrix)
mul_gene_list[,2]<-name
names(mul_gene_list) <- c('n','genes') 
mul_gene_list[,3]<-0
for(i in 1:nrow(mul_gene_list))
{
  gene_find <- mul_gene_list[i,2]
  index_find <- which(colnames(SM_mut)==gene_find)      
  if(length(index_find)==0)
  {
    mul_gene_list[i,3] <- 0
    next()
  }
  mul_gene_list[i,3] <- sum(SM_mut[,index_find])/nrow(SM_mut)  
}
frequency <- matrix(0,nrow(AdjMatrix),2)
frequency[,1]=mul_gene_list[,2]
frequency[,2]=mul_gene_list[,3]
rownames(frequency)=mul_gene_list[,2]
total_graph<-AdjMatrix
H_G=c()
for(j in 1:length(group))###calculate the entrophy for each sub-group
{
  sub_group=total_graph[group[[j]][,1],group[[j]][,1]]
  row.names(frequency)=mul_gene_list[,2]
  i_entropy=c()
  ECC<-matrix(0,nrow(sub_group),ncol(sub_group))
  for(i1 in 1:nrow(sub_group))
  {
    for (j1 in 1:nrow(sub_group)){
      number<-0
      if(sub_group[i1,j1]==1)
      {
        for (k1 in 1:nrow(sub_group)) {
          if(k1!=j1 && k1!=i1 && sub_group[i1,k1]==1 && sub_group[j1,k1]==1)
          {
            number<-number+1
          }
        }
        if(length(which(sub_group[i1,]==1))>1 && length(which(sub_group[j1,]==1))>1)
        {
          ECC[i1,j1]<-(number+1)/min((length(which(sub_group[i1,]==1))-1),(length(which(sub_group[j1,]==1))-1))
        }
      }
    }
  }
  SOECC<-matrix(0,nrow(sub_group),1)
  SOECC<-rowSums((ECC))
  normal_SOECC<-SOECC/max(SOECC)
  for(k in 1:nrow(sub_group))
  {
    
    wij=sub_group[k,which(sub_group[k,]!=0)]
    yj=frequency[colnames(sub_group)[which(sub_group[k,]!=0)],]
    if(is.null(dim(yj))==TRUE)
    {
      
      Wi=abs(sum(wij*log(as.numeric(frequency[row.names(sub_group)[k],2])/as.numeric(yj[2]))*as.numeric(frequency[row.names(sub_group)[k],2])))
    }
    else
    {
      
      Wi=abs(sum(wij*log(as.numeric(frequency[row.names(sub_group)[k],2])/as.numeric(yj[,2]))*as.numeric(frequency[row.names(sub_group)[k],2])))
    }
    
    Ei=Wi*normal_SOECC[k]
    i_entropy=rbind(i_entropy,entropy=Ei)
    
  }
  group[[j]]=cbind(group[[j]],entrophy=i_entropy)
}

finalresult=group
finalresult1=c()
for(i in 1:length(finalresult))
{
  finalresult1=rbind(finalresult1,finalresult[[i]])
}

gene=unique(finalresult1[,1])
total_gene=finalresult1

mul_gene_list[,4]<-0
for(i in 1:nrow(mul_gene_list)){   
  gene_name1 <- mul_gene_list[i,2]   
  gene_index1 <- which(total_gene[,1]==gene_name1)
  if(length(gene_index1)==0)next()
  mul_gene_list[i,4] <- as.numeric(total_gene[gene_index1,2])
}


mrna_exp <- R_mut
gene_exp1 <- matrix(data=0,nrow=nrow(mrna_exp),ncol=2)
gene_exp1[,1] <- mrna_exp[,1]
mrna_exp=t(mrna_exp)
colnames(mrna_exp)=mrna_exp[1,]
mrna_exp <- mrna_exp[-1,]
mrna_exp=t(mrna_exp)
for(i in 1:nrow(mrna_exp))
{
  m1 <- mean(as.numeric(mrna_exp[i,1:113]))      
  m2 <- mean(as.numeric(mrna_exp[i,114:1204]))   
  var1 <- sd(as.numeric(mrna_exp[i,1:113]))
  var2 <- sd(as.numeric(mrna_exp[i,114:1204]))
  var_sum <- var1^2+var2^2
  sum1 <- (m1-m2)^2/(4*var_sum) 
  sum2 <-  0.5*log(var_sum/(2*var1*var2))   
  gene_exp1[i,2] <- sum1+sum2   
}

mul_gene_list[,5]<-0
for(i in 1:nrow(mul_gene_list)){   
  gene_name2 <- mul_gene_list[i,2]   
  gene_index2 <- which(gene_exp1[,1]==gene_name2)
  if(length(gene_index2)==0)next()
  mul_gene_list[i,5] <- as.numeric(gene_exp1[gene_index2,2])
}
dele_index <- which(mul_gene_list[,5]=='Inf')
mul_gene_list[dele_index,5] <- 0   
mul_gene_list[,5][is.na(mul_gene_list[,5])]<-0
gene_exp <- matrix(data=0,nrow=nrow(mirna_exp),ncol=2)
gene_exp[,1] <- mirna_exp[,1]
rownames(mirna_exp) <- mirna_exp[,1]
mirna_exp <- mirna_exp[,-1]

for(i in 1:nrow(mirna_exp))
{
  m1 <- mean(as.numeric(mirna_exp[i,1:104]))     
  m2 <- mean(as.numeric(mirna_exp[i,105:1207]))   
  var1 <- sd(as.numeric(mirna_exp[i,1:104]))
  var2 <- sd(as.numeric(mirna_exp[i,105:1207]))
  var_sum <- var1^2+var2^2
  sum1 <- (m1-m2)^2/(4*var_sum)
  sum2 <-  0.5*log(var_sum/(2*var1*var2))
  gene_exp[i,2] <- sum1+sum2
}
dele_index1<- which(gene_exp[,2]=='Inf')
gene_exp[dele_index1,2] <- 0

mirna_list <- matrix(data=0,nrow =nrow(mirna_list1),ncol = 3)
mirna_list[,1]<-mirna_list1[,2]
mirna_list[,2]<-mirna_list1[,1]
mirna_list[,3]<-mirna_list1[,3]
mirna_list<-mirna_list[-1,]
rna_list <- which(mirna_list2[,3]==1)
mirna_list3 <- matrix(data=0,nrow = length(rna_list),ncol = 3)
for (i in 1:length(rna_list)) {
  index1 <- rna_list[i]
  for (j in 1:3) {
    mirna_list3[i,j] <- mirna_list2[index1,j]
  }
}

mirna_list<-rbind(mirna_list,mirna_list3)

mirna_list_filtered<- matrix(nrow = 0, ncol = 3)
for (i in 1:nrow(mirna_list)) {

  if(as.numeric(mirna_list[i,3])>=0.93){
    mirna_list_filtered<-rbind(mirna_list_filtered,mirna_list[i,])
  }
}
FF<-t(t(mirna_list_filtered))
mul_gene_list[,6] <- 0
for(i in 1:nrow(mul_gene_list))
{
  have_gene <- which(FF[,2]==mul_gene_list[i,2])
  mul_gene_list[i,6] <- length(have_gene)
}
mul_gene_list[,7] <- 0
for (i in 1:nrow(mul_gene_list)) {
  if(mul_gene_list[i,6]==0)next()
  now_gene <- mul_gene_list[i,2] 
  mirna_index <- which(FF[,2]==now_gene) 
  mirna_value <- 0
  weight <- 0
  cont=0
  for (j in 1:length(mirna_index)) {  
    index1 <- mirna_index[j]
    find_mirna <- FF[index1,1]  
    weight <- FF[index1,3]
    if(weight==0)next()
    index2 <- which(gene_exp[,1]==find_mirna)
    if(length(index2)==0)next()
    if(gene_exp[index2,2]==0)next()
    mirna_value1 <- as.numeric(gene_exp[index2,2])
    cont <- cont+1
    mirna_value <- mirna_value + mirna_value1    
  }
  if(cont==0)cont=1
  mul_gene_list[i,7] <- mirna_value    
}
write.table(mul_gene_list[,2],'genename.txt',quote=FALSE, row.names=FALSE,col.names = FALSE)
write.table(mul_gene_list[,4],'MAC.txt',quote=FALSE, row.names=FALSE,col.names = FALSE)
write.table(mul_gene_list[,5],'mrna_score.txt',quote=FALSE, row.names=FALSE,col.names = FALSE)
write.table(mul_gene_list[,7],'mirna_score.txt',quote=FALSE, row.names=FALSE,col.names = FALSE)


