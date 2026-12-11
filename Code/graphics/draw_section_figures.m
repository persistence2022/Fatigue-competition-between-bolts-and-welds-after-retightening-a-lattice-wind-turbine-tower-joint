function draw_section_figures(out,dest)
if ~isfolder(dest), mkdir(dest); end
c=palette;
read=@(name) readtable(fullfile(out,name+".csv"),'TextType','string');
A=read("section40"); V=read("overlap"); Z=read("profiles"); R=read("decision");
R=R(R.kind=="grid",:);
C=jsondecode(fileread(fullfile(out,'config.json')));
rads=C.radii(:)'; st={'-','--',':'}; mk={'o','s','^'};
f=sheet;ax=frame(f,1);x=A.phi;
series(ax,x,A.prior/max(A.prior),c.p,'-','o',12);
series(ax,x,A.future/max(A.future),c.g,'--','s',12);
angular(ax,'Material azimuth (°)','Normalized rate'); ylim(ax,[0 1.06]);
leg(ax,{'Prior','Subsequent'})
ax=frame(f,2); z=Z(Z.n==43500&Z.weld=="DNV_normal",:);
b=V(V.n==43500&V.weld=="DNV_normal",:);
series(ax,b.phi,100*(b.overlap-1),c.b,'-','o',12);
yline(ax,0,'--','Color',c.g,'LineWidth',1.1);
angular(ax,'Registration shift (°)','Target excess (%)');leg(ax,{'Pointwise test','Threshold'})
ax=frame(f,3);
series(ax,z.phi,z.before/1000,c.b,'-','o',12);
series(ax,z.phi,z.side/1000,c.o,'--','s',16);
series(ax,z.phi,z.toe/1000,c.t,':','^',16);
angular(ax,'Registration shift (°)','Horizon (10^3 blocks)');leg(ax,{'Keep','Side','Toe'})
ax=frame(f,4);
for k=1:2
 s=Z(Z.n==43500&Z.weld=="DNV_normal",:);if k==2,s=Z(Z.n==43500&Z.weld=="DNV_sector",:);end
 if k==1,series(ax,s.phi,100*(s.gain-1),c.b,'-','o',12);else,series(ax,s.phi,100*(s.gain-1),c.t,'--','s',12);end
end
yline(ax,10,':','Color',c.g,'LineWidth',1.2);leg(ax,{'Normal','Sector','Target'})
angular(ax,'Registration shift (°)','Gain (%)');ylim(ax,[-3 50]);ship(f,dest,'Figure_6');
f=sheet;
for i=1:2
 a=frame(f,i);old=["L0","L1"];target=["H0","H1"];if i==2,target=old;end
 cs=[c.b;c.p];for j=1:2
   t=R(R.old==old(j)&R.future==target(j),:);y=[];z=[];
   for rr=rads,q=t(t.radius==rr,:);y(end+1)=sum(q.status==1);z(end+1)=sum(q.coupled>C.tau+C.tie);end
   series(a,rads,y,cs(j,:),st{j},mk{j},1);if i==2&&j==2,series(a,rads,z,c.g,':','^',1);end
 end
 set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Guaranteed cases')
 if i==1,leg(a,{'0.005','0.001'});else,leg(a,{'0.005','0.001','0.001 common'});end
end
a=frame(f,3);v=zeros(3,3);ids=["U","W45","W225"];for i=1:3,for j=1:3,q=R(R.old==ids(i)&R.future==ids(j)&R.radius==45,:);v(i,j)=sum(q.status==1);end,end
for i=1:3,for j=1:3
 rectangle(a,'Position',[j-.48 i-.48 .96 .96],'FaceColor',[.95 .97 .98]*(1-.62*v(i,j)/max(v(:)))+c.b*(.62*v(i,j)/max(v(:))),'EdgeColor','w');
 text(a,j,i,num2str(v(i,j)),'HorizontalAlignment','center','FontWeight','bold','FontSize',10)
end,end
axis(a,[.45 3.55 .48 3.52]);set(a,'YDir','reverse','XTick',1:3,'XTickLabel',ids,'YTick',1:3,'YTickLabel',ids,'YGrid','off');xlabel(a,'Subsequent field');ylabel(a,'Prior field')
a=frame(f,4);t=R(R.old=="W225"&R.future=="U",:);
y=zeros(numel(rads),3);for k=1:numel(rads),q=t(t.radius==rads(k),:);y(k,:)=[sum(q.lower>C.tau+C.tie),sum(q.peakFloor>C.tau+C.tie),sum(q.forceFloor>C.tau+C.tie)];end
series(a,rads,y(:,1),c.b,'-','o',1);series(a,rads,y(:,2),c.p,'--','s',1);series(a,rads,y(:,3),c.g,':','^',1);set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Guaranteed cases');leg(a,{'Best','Prior peak','Min. force'});ship(f,dest,'Figure_S6')
end
function c=palette
c.b=[0 114 178]/255;c.o=[213 94 0]/255;c.t=[0 134 107]/255;c.p=[120 81 169]/255;c.g=[89 102 117]/255;c.k=[27 48 65]/255;
end
function f=sheet
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 13.9],...
 'PaperUnits','centimeters','PaperSize',[18 13.9],'PaperPosition',[0 0 18 13.9],'Renderer','painters',...
 'DefaultTextFontName','Times New Roman','DefaultAxesFontName','Times New Roman','DefaultTextFontSize',9,'DefaultAxesFontSize',9);
end
function a=frame(f,i)
l=mod(i-1,2)*9;bt=(2-ceil(i/2))*6.95;
a=axes(f,'Units','centimeters','Position',[1.65+l 1.38+bt 6.78 4.19],'Box','off','TickDir','out','LineWidth',.8,'FontSize',9,...
 'TickLength',[.018 .018],'XColor',[.14 .18 .24],'YColor',[.14 .18 .24],'YGrid','on','GridColor',[.84 .87 .9],...
 'GridAlpha',1,'GridLineStyle',':','LabelFontSizeMultiplier',1,'Layer','top');
hold(a,'on')
annotation(f,'textbox','Units','centimeters','Position',[l+.12 bt+5.85 1 .7],...
 'String',['(' char(96+i) ')'],'LineStyle','none','FontName','Times New Roman','FontWeight','bold','FontSize',11,...
 'Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function p=getframepos(i)
p=[1.65+mod(i-1,2)*9 1.38+(2-ceil(i/2))*6.95 6.78 4.19];
end
function h=series(a,x,y,cc,style,mark,stride)
h=plot(a,x,y,'Color',cc,'LineWidth',1.5,'LineStyle',style,'Marker',mark,'MarkerSize',3.65,...
 'MarkerFaceColor','w','MarkerIndices',1:stride:numel(x));
end
function leg(a,s)
q=get(a,'Position');h=legend(a,s,'Box','off','Orientation','horizontal','Units','centimeters','FontName','Times New Roman','FontSize',8.7,'AutoUpdate','off');set(h,'ItemTokenSize',[14 8]);drawnow
w=h.Position(3);h.Position(1)=q(1)+q(3)/2-w/2-.15;
h.Position(2)=q(2)+q(4)+.65-h.Position(4)/2;
end
function angular(a,x,y)
set(a,'XLim',[-184 184],'XTick',-180:90:180);xlabel(a,x);ylabel(a,y)
end
function ship(f,dest,name)
drawnow
savefig(f,fullfile(dest,[name '.fig']))
print(f,fullfile(dest,[name '.pdf']),'-dpdf','-painters')
print(f,fullfile(dest,[name '.png']),'-dpng','-r320')
close(f)
end
