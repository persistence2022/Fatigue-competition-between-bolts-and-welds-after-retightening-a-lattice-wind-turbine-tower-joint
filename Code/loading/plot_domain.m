function plot_domain()
d=fileparts(mfilename('fullpath')); dest=fullfile(fileparts(d),'figures');
if ~isfolder(dest),mkdir(dest);end
get=@(s)readtable(fullfile(d,s),'TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
T=get('support_summary.csv'); D=get('concurrent_by_trajectory.csv');
blue=[0 114 178]/255; purple=[120 81 169]/255; orange=[213 94 0]/255; gray=[89 102 117]/255;
ink=[35 48 63]/255; silver=[191 200 208]/255;
assert(height(D)==342)
f=sheet(180,139);
names=["dlc1.2","dlc2.4a","dlc2.4b","dlc2.4c","dlc3.1","dlc4.1","dlc6.4"];
ns=arrayfun(@(q)sum(D.dlc==q),names);
labels=erase(names,'dlc')+" ("+string(ns)+")";
x=frame(f,[24 86 60.5 40.5],'a');
first=gobjects(1,2);
for j=1:7
 for r=1:2
  if r==1,mode="raw168p5";color=blue;shape='o'; y=8-j+.16;
  else,mode="centered168p5";color=orange;shape='^';y=8-j-.16;end
  Z=T(T.variant==mode & T.dlc==names(j),:);
  p=plot(x,[Z.q_min Z.q_max],[y y],['-' shape],'Color',color,'MarkerSize',3.1,'LineWidth',1.5,'MarkerFaceColor','w');
  if j==1,first(r)=p;end
 end
end
bycase(x,labels,[-5.4 5.4],[-5 -2.5 0 2.5 5]);xlabel(x,'Load coordinate {\itq}')
lg(x,{'Raw','Centred'},[28 129 51 6.2],first)
x=frame(f,[114 86 60.5 40.5],'b');first=gobjects(1,2);
records=table();
for j=1:7
 row=D(D.dlc==names(j),:);
 for ix=1:2
  if ix==1, ys=row.rho_My_Mz;color=blue;shape='o'; y=8-j+.16;
  else,ys=row.rho_My_Fx;color=orange;shape='^';y=8-j-.16;end
  vv=quants(ys);
  plot(x,vv([1 3]),[y y],'-','LineWidth',1.5,'Color',color)
  m1=plot(x,vv(2),y,shape,'Color',color,'MarkerSize',4,'MarkerFaceColor','w','LineWidth',1.05);
  if j==1,first(ix)=m1;end
 end
end
bycase(x,labels,[-.73 1.09],[-.5 0 .5 1]);xlabel(x,'Correlation with {\itM}_{y}')
lg(x,{'{\itM}_{z}','{\itF}_{x}'},[128 129 34.5 6.2],first)
for k=1:2
 if k==1,x=frame(f,[24 18.5 60.5 40.5],'c');col=blue;else,x=frame(f,[114 18.5 60.5 40.5],'d');col=orange;end
 for j=1:7
  row=D(D.dlc==names(j),:);
  if k==1,v=row.concurrent_peak_ratio;else,v=row.lag_abs_s./row.duration_s;end
  q=quants(v);y=8-j;
  [~,rank]=sort(v);off=zeros(numel(v),1);off(rank)=.37*(mod((1:numel(v))*0.61803398875,1)-.5);
  plot(x,v,y+off,'.','MarkerSize',4.5,'Color',silver)
  plot(x,q([1 3]),[y y],'-','Color',col,'LineWidth',1.5)
  plot(x,q(2),y,'d','Color',col,'MarkerSize',4.4,'MarkerFaceColor','w','LineWidth',1.2)
  this=table(names(j),k,numel(v),q(1),q(2),q(3),'VariableNames',{'dlc','panel_index_c1_d2','n','q25','q50','q75'});
  records=[records;this];
 end
 bycase(x,labels,[-.035 1.03],[0 .25 .5 .75 1])
 if k==1,xlabel(x,'Concurrent torsion peak ratio');else,xlabel(x,'Peak-time gap / record duration');end
end
writetable(records,fullfile(d,'FigS01_peak_quartiles.csv'),'Encoding','UTF-8')
ship(f,dest,'Figure_S1')
end
function v=quants(y)
n=numel(y);v=interp1(1:n,sort(y),1+(n-1)*[.25 .5 .75]);
end
function bycase(x,n,r,t)
set(x,'YLim',[.45 7.55],'YTick',1:7,'YTickLabel',flip(n),'XLim',r,'XTick',t,'XGrid','on','YGrid','off')
end
function f=sheet(width,height)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 width/10 height/10],...
 'PaperUnits','centimeters','PaperSize',[width height]/10,'PaperPosition',[0 0 width height]/10,'Renderer','painters',...
 'DefaultTextFontName','Times New Roman','DefaultAxesFontName','Times New Roman','DefaultTextFontSize',9,'DefaultAxesFontSize',9);
end
function x=frame(f,r,k)
x=axes(f,'Units','centimeters','Position',r/10,'Box','off','TickDir','out','LineWidth',.8,'FontSize',9,...
 'TickLength',[.018 .018],'XColor',[.14 .18 .24],'YColor',[.14 .18 .24],'YGrid','on','GridColor',[.84 .87 .9],...
 'GridAlpha',1,'GridLineStyle',':','LabelFontSizeMultiplier',1,'Layer','top');
hold(x,'on')
if r(1)<90,x0=2;else,x0=92;end
annotation(f,'textbox','Units','centimeters','Position',[x0 r(2)+r(4)+1.6 11 7]/10,...
 'String',['(' k ')'],'LineStyle','none','FontName','Times New Roman','FontWeight','bold','FontSize',11,...
 'Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function h=lg(x,str,r,handles)
if nargin==3,h=legend(x,str);else,h=legend(x,handles,str);end
set(h,'Box','off','Orientation','horizontal','Units','centimeters','FontName','Times New Roman','FontSize',9,...
 'ItemTokenSize',[15 8],'Position',r/10,'AutoUpdate','off')
end
function ship(f,dest,name)
drawnow
savefig(f,fullfile(dest,[name '.fig']))
print(f,fullfile(dest,[name '.pdf']),'-dpdf','-painters')
print(f,fullfile(dest,[name '.png']),'-dpng','-r360')
close(f)
end
