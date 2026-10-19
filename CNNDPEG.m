% This script demonstare the CNNDPEG alogorithm  
clear
clc
load dataset1\iris
M = iris(:,1:end-1);
%M = data;
realClust= iris(:,end);
%realClust = label;
%perform SVD - the result are 3 matrixes s.t  genes x S x samples = M
[genes,S,samples] = svd(M,0);
dims= 2;
X0=genes(:,1:dims);

%X0 = M; %if don't use of SVD
% data normalization (gives all vector unit length)
%New Normalization
lambda1 = mean(sqrt(sum(X0.^2,2)));
xyData = X0./lambda1;
xyData1 = xyData;
calculatedNum=size(xyData,1);
Dist=pdist2(xyData,xyData);
drawplotR(xyData,realClust);

%......................................................................................................................

[FinalPFq,FinalPForCalcNeigh,Rmat,APxyData,TargetL,Neighmat]=fineq(xyData,dims);%Returns the centers and radii of ellipses.
q = FinalPFq;
FinalNeighAmount  = FinalPForCalcNeigh;
xyData = APxyData;
 

% QC
tic
D=graddesc(xyData,q,80,FinalNeighAmount);  %performs gradient descent on xyData 
% call function to expand dv to data in Apollonius circles
[FDnew] = Extendgradient(TargetL,Neighmat,D,calculatedNum,Dist,dims); 

D = FDnew;
clust=FineCluster(D,0.1); % "collapse" the points to their final places and return the division of data into clusters  
toc                        
%.......................................................................................................................
%Evaluation ..........
[ACC,Rcall,FPR,Precision,F1_score,JaccardIndicator, Minkowski]= accuracyfine (realClust,clust);
%plotClust;
xyData = xyData1;
drawplot(xyData,clust);
