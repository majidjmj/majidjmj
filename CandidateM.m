
function CMSorted = CandidateM(indescesDataM,CountindescesData,L1,Dist)
%This function return points in data set that remaind as a  Mi and sorted based on distance from farthest to nearest.


DisCM = zeros(1,CountindescesData);
for c = 1:CountindescesData %  return the List of point(remain data points) candid for M that descending sortet based on distance
   DisCM(1,c) = Dist(L1,indescesDataM(c,1)); 
   DisCM1{1,c} = [Dist(L1,indescesDataM(c,1)), indescesDataM(c,1)];
end;
DisCM = unique(DisCM);
[DisCMount]=sort(DisCM,'descend'); %sorted from farthest to nearest
%............................................................................................................... 
CountCM1 = size(DisCMount,2);
CMSorted = zeros(1,CountCM1); %return  the indesces  List of point(remain data points) candid for M that descending sortet based on distance
for cc = 1:CountCM1
for ccc = 1: CountindescesData
	  CComp = DisCM1{1,ccc};
 if  DisCMount(1,cc) == CComp(1,1); 
     CMSorted(1,cc) =  CComp(1,2);
 end
end;
end;







end

