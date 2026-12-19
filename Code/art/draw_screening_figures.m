function draw_screening_figures(out,dest)
if ~isfolder(dest),mkdir(dest);end
c=palette;
read=@(f) readtable(fullfile(out,f+".csv") ,'TextType','string','Encoding','UTF-8');
R=read("decision"); R=R(R.kind=="grid",:);
O=read("phase_onset"); B=read("robust_onset"); Y=read("uncertainty");
E=read("threshold"); L=read("ablation"); K=read("resolution");
C=jsondecode(fileread(fullfile(fileparts(fileparts(out)),'Inputs','competition','config.json')));
rads=C.radii(:)';arms=["DNV_normal","DNV_sector","IIW_sector"];tags={'DNV normal','DNV sector','IIW sector'};col=[c.b;c.t;c.o];st={'-','--',':'};mk={'o','s','^'};
f=sheet; a=frame(f,1);
for j=1:3
 t=O(O.weld==arms(j)&O.tau==C.tau,:);series(a,t.shift,100*(1-t.onset),col(j,:),st{j},mk{j},600);
end
set(a,'YScale','log');angular(a,'Registration shift (°)','Unused damage allowance (%)');leg(a,tags)
a=frame(f,2);
for j=1:3
 t=B(B.weld==arms(j)&B.tau==C.tau,:);series(a,t.radius,t.windowBlocks,col(j,:),st{j},mk{j},8);
end
set(a,'YScale','log','XTick',0:45:180);xlabel(a,'Angular half-width (°)');ylabel(a,'Window (prior blocks)');leg(a,tags)
a=frame(f,3);
for j=1:3
 t=B(B.weld==arms(j)&B.radius==180,:);series(a,100*(t.tau-1),1e4*(1-t.guaranteed)/2,col(j,:),st{j},mk{j},1)
end
xlabel(a,'Target gain (%)');ylabel(a,'Exposure half-width (10^{-4})');leg(a,tags)
a=frame(f,4);
for j=1:3
 t=B(B.weld==arms(j)&B.tau==C.tau,:);series(a,t.radius,100*(t.guaranteed-t.possible),col(j,:),st{j},mk{j},8);
end
xlabel(a,'Angular half-width (°)');ylabel(a,'Unresolved width (% of limit)');set(a,'XTick',0:45:180);leg(a,tags);ship(f,dest,'Figure_8')
f=sheet;
for i=1:2
 a=frame(f,i);
 if i==1,t=R(R.old=="W225"&R.future=="U",:);else,t=R;end
 y=zeros(numel(rads),3);
 for k=1:numel(rads)
  q=t(t.radius==rads(k),:);y(k,:)=[sum(q.status==1),sum(q.status==0),sum(q.g0>C.tau+C.tie)];
 end
 series(a,rads,y(:,1),c.b,'-','o',1);series(a,rads,y(:,2),c.p,'--','s',1);series(a,rads,y(:,3),c.g,':','^',1);
 set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Number of cases');leg(a,{'Guaranteed','Open','Aligned'})
end
a=frame(f,3);t=R(R.old=="W225"&R.future=="U"&R.x==.99&R.bolt=="W3",:);
for j=1:3
 q=t(t.weld+"_"+t.view==arms(j),:);series(a,q.radius,100*(q.lower-1),col(j,:),st{j},mk{j},1);
end
yline(a,10,':','Color',c.g);set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Guaranteed gain (%)');leg(a,tags)
a=frame(f,4);t=R(R.old=="W225"&R.future=="U"&R.radius==0&R.weld=="DNV"&R.view=="sector",:);
names=["W3","EC3"];cp=[c.b;c.g];for j=1:2
 q=t(t.bolt==names(j)&t.x>0,:);h=(1-q.x).*q.n./q.x;
 series(a,q.x,q.keep0./h,cp(j,:),st{j},mk{j},1)
end
yline(a,1,':','Color',c.g);set(a,'YScale','log','XLim',[.22 1.015]);xlabel(a,'Prior exposure fraction');ylabel(a,'Redistributed / unchanged');leg(a,{'W3','EC3','Parity'});ship(f,dest,'Figure_7')
f=sheet;
for i=1:2
 a=frame(f,i);sz=[43500 44000];t=Y(Y.weld=="DNV_normal"&Y.n==sz(i),:);eps=[0 .05 .10];cs=[c.b;c.p;c.o];
 for j=1:3,q=t(abs(t.eps-eps(j))<1e-12,:);series(a,q.radius,100*(q.stressRatio-1),cs(j,:),st{j},mk{j},8);end
 yline(a,10,'-.','Color',c.g);set(a,'XTick',0:45:180);xlabel(a,'Angular half-width (°)');ylabel(a,'Lower gain bound (%)');leg(a,{'0%','5%','10%'})
end
a=frame(f,3);t=E(E.n==43500&E.weld=="DNV_normal",:);
series(a,100*(t.tau-1),100*t.mainSlack,c.b,'-','o',1);series(a,100*(t.tau-1),100*t.sideSlack,c.o,'--','s',1);series(a,100*(t.tau-1),100*t.toeSlack,c.t,':','^',1);xlabel(a,'Target gain (%)');ylabel(a,'Damage headroom (%)');leg(a,{'Main','Side','Toe'})
a=frame(f,4);q=L(L.n==43500&L.weld=="DNV_normal",:);series(a,q.radius,100*(q.complete-1),c.k,'-','o',1);series(a,q.radius,100*(q.omitSide-1),c.o,'--','s',1);series(a,q.radius,100*(q.mainOnly-1),c.p,':','^',1);
set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Guaranteed gain (%)');leg(a,{'All','No side','Main only'});ship(f,dest,'Figure_S7')
f=sheet;
for i=1:2
 a=frame(f,i);old=["L0","L1"];target=["H0","H1"];if i==2,target=old;end
 cs=[c.b;c.p];for j=1:2
   t=R(R.old==old(j)&R.future==target(j),:);y=[];z=[];
   for rr=rads,q=t(t.radius==rr,:);y(end+1)=sum(q.status==1);z(end+1)=sum(q.coupled>C.tau+C.tie);end
   series(a,rads,y,cs(j,:),st{j},mk{j},1);if i==2&&j==2,series(a,rads,z,c.g,':','^',1);end
 end
 set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Cases above target')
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
series(a,rads,y(:,1),c.b,'-','o',1);series(a,rads,y(:,2),c.p,'--','s',1);series(a,rads,y(:,3),c.g,':','^',1);set(a,'XTick',[0 30 60 90 180]);xlabel(a,'Angular half-width (°)');ylabel(a,'Cases above target');leg(a,{'Best','Prior peak','Min. force'});ship(f,dest,'Figure_S6')
f=sheet;ids=["DNV_normal","DNV_sector","IIW_normal","IIW_sector"];
for i=1:2
 a=frame(f,i);z=K(K.weld==ids(i)&K.n==43500,:);steps=unique(z.step);lo=[];hi=[];po=[];
 for s=steps(:)',t=z(z.step==s,:);lo(end+1)=min(t.aboveShare);hi(end+1)=max(t.aboveShare);po(end+1)=t.aboveShare(1);end
 for k=1:numel(steps),plot(a,[1;1]*steps(k),100*[lo(k);hi(k)],'Color',c.p,'LineWidth',2);end
 plot(a,steps,100*po,'o','Color',c.b,'MarkerFaceColor','w','LineWidth',1.2);
 z=K(K.weld==ids(i)&K.n==44000,:);for s=steps(:)',t=z(z.step==s,:);plot(a,[1;1]*(s+.8),100*[min(t.aboveShare);max(t.aboveShare)],'Color',c.g,'LineWidth',2);plot(a,s+.8,100*t.aboveShare(1),'s','Color',c.o,'LineWidth',1.2);end
 set(a,'XLim',[-1 34],'XTick',[2.5 10 15 30],'YLim',[-3 70]);xlabel(a,'Angular increment (°)');ylabel(a,'Shifts above target (%)')
 h1=plot(a,nan,nan,'o-','Color',c.b);h2=plot(a,nan,nan,'s-','Color',c.o);
 hh=legend(a,[h1,h2],{'43,500','44,000'});set(hh,'Box','off','Orientation','horizontal','Location','northoutside','FontSize',9,'ItemTokenSize',[14 8]);set(a,'Position',getframepos(i));
end
data=fileparts(out);
Q=readtable(fullfile(data,'angles','registration.csv'),'TextType','string');
a=frame(f,3);
for j=1:2
 code=["L0","L1"];t=Q(Q.old==code(j)&Q.material==Q.shift,:);
 series(a,1:height(t),t.lower,col(j,:),st{j},mk{j},1);
end
yline(a,1.1,':','Color',c.g,'LineWidth',1.2);
set(a,'XLim',[.85 5.15],'XTick',1:5,'XTickLabel',{'2.5','0.25','0.1','0.05','0.025'},'YLim',[1.083 1.123]);
xlabel(a,'Common angular step (°)');ylabel(a,'Lower horizon ratio');leg(a,{'L0 to H0','L1 to H1','Ratio 1.10'})
a=frame(f,4);T=readtable(fullfile(data,'angles','screen_convergence.csv'),'TextType','string');
T=T(T.material==T.shift & T.material>.025,:);
assert(height(T)==4)
yy=[T.relLower T.relUpper T.relReports];
for j=1:3,series(a,1:4,yy(:,j),col(j,:),st{j},mk{j},1);end
set(a,'XLim',[.9 4.1],'XTick',1:4,'XTickLabel',{'2.5','0.25','0.1','0.05'},'YLim',[3.e-6 .18],'YScale','log','YMinorGrid','off');
xlabel(a,'Common angular step (°)');ylabel(a,'Maximum relative difference');leg(a,{'Lower bound','Upper bound','Reports'})
ship(f,dest,'Figure_S8')
f=sheet;
for i=1:4
 a=frame(f,i);z=L(L.weld==ids(i)&L.n==44000,:);series(a,z.radius,100*(z.complete-1),c.k,'-','o',1);
 series(a,z.radius,100*(z.omitToe-1),c.t,'--','s',1);series(a,z.radius,100*(z.omitSide-1),c.o,':','^',1);
 series(a,z.radius,100*(z.mainOnly-1),c.b,'-.','d',1);xlabel(a,'Angular half-width (°)');ylabel(a,'Guaranteed gain (%)');set(a,'XTick',[0 30 60 90 180]);leg(a,{'All','No toe','No side','Main'})
end
ship(f,dest,'Figure_S9')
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


close(f)
end
