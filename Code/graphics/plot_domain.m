function plot_domain()
d=fileparts(mfilename('fullpath')); dest=fullfile(fileparts(d),'Outputs');
if ~isfolder(dest),mkdir(dest);end
get=@(s)readtable(fullfile(d,s),'TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
A=get('preload_source_288.csv'); B=get('preload_difference_192.csv');
T=get('support_summary.csv'); E=get('my_positive_bins.csv'); D=get('concurrent_by_trajectory.csv');
blue=[0 114 178]/255; purple=[120 81 169]/255; orange=[213 94 0]/255; gray=[89 102 117]/255;
ink=[35 48 63]/255; silver=[191 200 208]/255;
assert(height(A)==288 && height(B)==192 && height(D)==342 && height(E)==1516)
f=sheet(180,139);
x=frame(f,[21 86 63.5 40.5],'a');
for name=["U","W45","W225"]
    t=sortrows(A(A.group=="main" & A.layout==name,:),'angle_deg');
    if name=="U", color=gray; shape='-^'; fill='w'; sz=3.6;
    elseif name=="W45", color=purple; shape='-o';fill='w';sz=4.2;
    else,color=blue;shape='--s';fill=blue;sz=2.6;end
    plot(x,t.angle_deg,t.SF1_N/1000,shape,'Color',color,'MarkerSize',sz,'MarkerFaceColor',fill,'LineWidth',1.5);
end
set(x,'XLim',[0 360],'XTick',0:90:360,'YLim',[235 700],'YTick',300:100:700)
xlabel(x,'Main-bolt azimuth (°)');ylabel(x,'Equilibrated force (kN)')
lg(x,{'U','W45','W225'},[21 129 63.5 6.2])
x=frame(f,[111 86 63.5 40.5],'b');
hold(x,'on')
for w=[45 225]
    t=sortrows(B(B.group=="main" & B.weak_sector_deg==w,:),'angle_deg');
    if w==45,color=purple;shape='-o';fill='w';sz=3.8;else,color=blue;shape='--s';fill=blue;sz=2.7;end
    plot(x,t.angle_deg,t.difference_from_command_change_N,shape,'Color',color,'MarkerSize',sz,'MarkerFaceColor',fill,'LineWidth',1.5)
end
set(x,'XLim',[0 360],'XTick',0:90:360,'YLim',[-4.6 3.7],'YTick',-4:2:2)
xlabel(x,'Main-bolt azimuth (°)');ylabel(x,'Force-change residual (N)')
lg(x,{'W45 to U','W225 to U'},[113 129 60 6.2])
x=frame(f,[21 18.5 63.5 40.5],'c');
z=B(B.group=="side",:);levels=unique(z.delta_SF1_N);m=zeros(numel(levels),2);
for j=1:numel(levels)
    m(j,1)=sum(z.delta_SF1_N==levels(j) & z.weak_sector_deg==45);
    m(j,2)=sum(z.delta_SF1_N==levels(j) & z.weak_sector_deg==225);
end
assert(all(sum(m)==72))
b=bar(x,1:numel(levels),m,.83,'grouped','LineWidth',.8);
b(1).FaceColor=[1 1 1];b(1).EdgeColor=purple;b(2).FaceColor=blue;b(2).EdgeColor=blue;
set(x,'XLim',[.45 4.55],'XTick',1:4,'XTickLabel',{'−31.25','0','31.25','62.50'},'YLim',[0 58],'YTick',0:10:50)
xlabel(x,'Side-bolt force difference (mN)');ylabel(x,'Number of side bolts')
for j=1:2
 for i=1:numel(levels)
  text(x,b(j).XEndPoints(i),m(i,j)+2.9,num2str(m(i,j)),'HorizontalAlignment','center','Color',ink,'FontSize',9);
 end
end
lg(x,{'W45 to U','W225 to U'},[23 61.5 60 6.2])
x=frame(f,[111 18.5 63.5 40.5],'d');
raw=T(T.variant=="raw168p5" & T.dlc=="all",:);center=T(T.variant=="centered168p5" & T.dlc=="all",:);
intervals=[-5 5;min(E.q_min) max(E.q_max);raw.q_min raw.q_max;center.q_min center.q_max];
cols=[ink;gray;blue;orange]; shapes={'s','d','o','^'};
for k=1:4
 y=5-k;
 plot(x,intervals(k,:),[y y],'-','LineWidth',1.5,'Color',cols(k,:))
 plot(x,intervals(k,:),[y y],shapes{k},'MarkerSize',4.3,'Color',cols(k,:),'LineWidth',1.15,'MarkerFaceColor','w')
end
set(x,'XLim',[-5.65 5.65],'XTick',[-5 -2.5 0 2.5 5],'YLim',[.4 4.6],'YTick',1:4,'YTickLabel',{'Centred','Raw','Spectrum','Diagnostic'},'XGrid','on','YGrid','off')
xlabel(x,'Load coordinate {\itq}')
ship(f,dest,'Fig03')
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
ship(f,dest,'FigS01')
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
