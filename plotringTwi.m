function plotringTwi(r1,r2,r3,idx)
% first color k will never be used, just occupies a position.
colors = 'krgbmkcyrgbmkcyrgbmkcyrgbmkcyrgbmkcyrgbmkcyrgbmkcyrgbmkcy';
% colors = linspecer(10,'sequential'); %'sequential','qualitative'
colors = parula(30);

if idx ==1
    plot3(r2(end),r3(end),r1(end),'ok','markersize',4); hold on;
    plot3(r2(end),-r3(end),r1(end),'ok','markersize',4); hold on;
    plot3(r2,r3,r1,'--','Color',[0.5,0.5,0.5],'Linewidth',1);
    plot3(r2,-r3,r1,'--','Color',[0.5,0.5,0.5],'Linewidth',1);
    plot3(2*r2(end)-r2,-r3,r1,'--','Color',[0.5,0.5,0.5],'Linewidth',1);
    plot3(2*r2(end)-r2,r3,r1,'--','Color',[0.5,0.5,0.5],'Linewidth',1);
else
 %   plot3(r2(end),r3(end),r1(end),'ok','markersize',6); hold on;
 %   plot3(r2(end),-r3(end),r1(end),'ok','markersize',6); hold on;
    plot3(r2,r3,r1,'k','Linewidth',2); hold on;
    plot3(r2,-r3,r1,'k','Linewidth',2);
    plot3(2*r2(end)-r2,-r3,r1,'k','Linewidth',2);
    plot3(2*r2(end)-r2,r3,r1,'k','Linewidth',2);
end

xlabel('2');ylabel('3');zlabel('1');
axis equal
% zlim([min([0,r1]),2.2]);
 xlim([-60 60])
 ylim([-60 60])
 zlim([-60 60])
%view(2);
grid on;
end