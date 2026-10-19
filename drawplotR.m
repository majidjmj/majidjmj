function drawplotR(xyData,realClust)
%subplot(2,2,1)

gscatter(xyData(:,1),xyData(:,2), realClust)
grid minor
      title('Data with realClust')
      xlabel('X1')
      ylabel('X2')
      %axis equal
%hold on	  
figure


     
        
end        