MAC=importdata('MAC.txt');
mrna=importdata('mrna_score.txt');
mirna=importdata('mirna_score.txt');
Pro=importdata('genename.txt');
number=17489;
RWPOCPF2=zeros(number,1);
   for i=1:number
      for j=i+1:number
           if mrna(i,1)>mrna(j,1) && mirna(i,1)>mirna(j,1)
              RWPOCPF2(i,1)=RWPOCPF2(i,1)+(mrna(i,1)-mrna(j,1))+(mirna(i,1)-mirna(j,1)); 
           end
           if mrna(i,1) <mrna(j,1) && mirna(i,1)<mirna(j,1) 
              RWPOCPF2(j,1)=RWPOCPF2(j,1)+(mrna(j,1)-mrna(i,1))+(mirna(j,1)-mirna(i,1));  
           end
      end     
  end
max2=max(RWPOCPF2);
tp2=(RWPOCPF2)/max2;
RWPOCPF=zeros(number,11);
for k=0:10
   for i=1:number
      for j=i+1:number
           if MAC(i,1)>MAC(j,1) && tp2(i,1)>tp2(j,1)
              RWPOCPF(i,k+1)=RWPOCPF(i,k+1)+(MAC(i,1)-MAC(j,1))+(tp2(i,1)-tp2(j,1)); 
           end
           if MAC(i,1) <MAC(j,1) && tp2(i,1)<tp2(j,1) 
              RWPOCPF(j,k+1)=RWPOCPF(j,k+1)+(MAC(j,1)-MAC(i,1))+(tp2(j,1)-tp2(i,1));  
           end
      end     
  end
end
