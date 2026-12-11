function draw_target_selection(here,dest)
T=readtable(fullfile(here,'target_opportunity.csv'),'TextType','string');
W=readtable(fullfile(here,'angular_witnesses.csv'),'TextType','string');
blue=[0 114 178]/255; orange=[213 94 0]/255; green=[0 134 107]/255; grey=[83 99 114]/255;
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18 13.9], ...
'PaperUnits','centimeters','PaperSize',[18 13.9],'PaperPosition',[0 0 18 13.9], ...
'Renderer','painters','DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',9);
r=unique(T.radius); a=panel(f,1); y=zeros(numel(r),2);
for i=1:numel(r), v=T.viableTargets(T.radius==r(i)); y(i,:)=[sum(v==1),sum(v>=2)];end
lines(a,r,y(:,1),blue,'-','o');lines(a,r,y(:,2),orange,'--','s');
format(a,'Angular half-width (°)','Configurations'); key(a,{'One candidate','Multiple candidates'});
a=panel(f,2); ids=["L0","L1","W225"];styles={'-','--',':'};marks={'o','s','^'};cols=[blue;orange;green];
for j=1:3
 vals=zeros(size(r));for i=1:numel(r)
  q=T(T.old==ids(j)&T.future==ids(j)&T.radius==r(i),:);vals(i)=max(q.viableTargets);
 end
 lines(a,r,vals,cols(j,:),styles{j},marks{j});
end
format(a,'Angular half-width (°)','Largest candidate set');set(a,'YTick',0:2:6,'YLim',[-.2 6.6]);key(a,{'L0','L1','W225'});
a=panel(f,3);v=T(T.old=="W225"&T.future=="W225"&T.x==.95&T.bolt=="W3"&T.weld=="DNV"&T.view=="normal",:);
lines(a,v.radius,v.upper,blue,'-','o');lines(a,v.radius,v.runnerUpUpper,orange,'--','s');
set(a,'YScale','log','YTick',[1 2 5 10 20],'YLim',[.9 25]);format(a,'Angular half-width (°)','Attainable horizon ratio');
key(a,{'Highest','Second highest'});
a=panel(f,4);v=W(W.old=="W225"&W.future=="W225"&W.x==.95&W.radius==180,:);
id=[4 21 20];mat=ones(3);for i=1:3,mat(i,i)=v.achievedUpper(v.target==id(i));assert(abs(v.highestOther(v.target==id(i))-1)<1e-11);end
for i=1:3,for j=1:3
 fac=log(mat(i,j))/log(max(mat,[],'all'));bg=(1-fac)*[.94 .96 .97]+fac*[0 .35 .55];
 rectangle(a,'Position',[j-.48 i-.48 .96 .96],'FaceColor',bg,'EdgeColor','w');
 tc=[.10 .16 .20];if fac>.52,tc=[1 1 1];end
 text(a,j,i,sprintf('%.4f',mat(i,j)),'Color',tc,'FontSize',9.6,'HorizontalAlignment','center');
end,end
axis(a,[.5 3.5 .5 3.5]);set(a,'YDir','reverse','XTick',1:3,'YTick',1:3,'XTickLabel',{'04','21','20'},'YTickLabel',{'04','21','20'},'YGrid','off');
xlabel(a,'Bolt selected for clearance');ylabel(a,'Bolt defining angular witness');
drawnow;savefig(f,fullfile(dest,'Figure_13.fig'));print(f,fullfile(dest,'Figure_13.pdf'),'-dpdf','-painters');print(f,fullfile(dest,'Figure_13.png'),'-dpng','-r320');close(f)
end
function a=panel(f,i)
l=mod(i-1,2)*9;b=(2-ceil(i/2))*6.95;
a=axes(f,'Units','centimeters','Position',[1.68+l 1.35+b 6.75 4.2],'Box','off','TickDir','out','LineWidth',.8,'YGrid','on','GridAlpha',.30,'GridLineStyle',':','FontSize',9,'LabelFontSizeMultiplier',1);hold(a,'on')
annotation(f,'textbox','Units','centimeters','Position',[l+.12 b+5.85 1 .7],'String',sprintf('(%c)',96+i),'LineStyle','none','FontName','Times New Roman','FontWeight','bold','FontSize',11,'Margin',0,'VerticalAlignment','middle');
end
function lines(a,x,y,c,sty,mark)
plot(a,x,y,'Color',c,'LineStyle',sty,'LineWidth',1.5,'Marker',mark,'MarkerSize',4,'MarkerFaceColor','w');
end
function format(a,xx,yy)
set(a,'XTick',[0 45 90 135 180],'XLim',[-3 185]);xlabel(a,xx);ylabel(a,yy);
end
function key(a,names)
p=a.Position;h=legend(a,names,'Location','northoutside','Orientation','horizontal','Box','off','FontSize',8.7);set(h,'ItemTokenSize',[13 8]);drawnow;a.Position=p;
end
