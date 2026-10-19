function drawplot(xyData,clust)
%subplot(2,2,1)



gscatter(xyData(:,1),xyData(:,2),clust)
        grid minor
        title('ClusteringWith LenardJones')
        xlabel('X1')
        ylabel('X2')
       % axis equal
      % axis([-2,2,-2,2]) 
       
%figure
%h = histogram2(xyData(:,1), xyData(:,2),'FaceColor','flat');
%colorbar
% h = figure;
  %  surf(xyData(:,1),xyData(:,2),clust(:,:,3))
   % alpha(0.3)
  %  ylabel('log_{10}(E threshold)')
   % xlabel('%knn')
   % zlabel('#K')
   % title('# Clusters ')     
        
end        