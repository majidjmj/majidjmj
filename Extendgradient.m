function [FDnew] = Extendgradient(TargetL,Neighmat,D,calculatedNum,Dist,dims)
Dnew = cell(1,calculatedNum); 
FDnew = [];
Tc = size(TargetL,1); %.........................Assign D to the points that are in Neighbor list of Target points
    for i = 1: Tc
	  prim = Neighmat{1,i};
	  count = size(prim,1);
	      for j=1:count
        Dnew{1,prim(j)} = D(i,:);		 
	     end;
   end;            %.........................Assign D to the points that are in Neighbor list of Target points

%......................................................................................
j =1;
for point= 1: calculatedNum %.................Retrun the points that have not D value
 if isempty(Dnew{1,point})
   RemainIndes(j,1) = point;
   j = j+1;
end;
end;
%.......................................................................................
%Rsize = size( RemainIndes,1);
if j>=2
CRemainIndes = size(RemainIndes,1);
CTarget = size(TargetL,1);  %.................Retrun the minimum Distance  Remain points that hvae not D value from TargetL
        for i=1:CRemainIndes
               for j= 1: CTarget
	               DRemainIndes(i,j) = Dist(RemainIndes(i), TargetL(j));
	           end;
        end;

        for i=1:CRemainIndes      
	          mind = min(DRemainIndes(i,:));
               for j =1: CTarget
		           if (DRemainIndes(i,j) == mind)
			         minIndes(i,1) = j;
			       end;
               end;		 
        end;                 %.................etrun the minimum Distance  Remain points that hvae not D value from TargetL

        
 for n = 1:CRemainIndes%.................................... Assign Nazdiktarin D to remaind points
   Dnew{1,RemainIndes(n)}= Dnew{1,TargetL(minIndes(n))};
end;
  
end%........................................................................................





Dnew = reshape(Dnew,calculatedNum,1);
%.................................... Assign Nazdiktarin D to remaind points


ss = size(Dnew,1);
for i = 1:ss
FDnew(i,:) = Dnew{i,:};
end;


	  

end