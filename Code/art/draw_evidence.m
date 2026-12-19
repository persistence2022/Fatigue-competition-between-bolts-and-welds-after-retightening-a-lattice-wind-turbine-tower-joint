function draw_evidence(data,inputs,folder,groups)
c.b=[0 114 178]/255;c.o=[213 94 0]/255;c.t=[0 134 107]/255;c.p=[120 81 169]/255;
c.g=[89 102 117]/255;c.k=[27 48 65]/255;c.a=[175 110 2]/255;c.l=[156 178 196]/255;
get=@(s)lookup(fullfile(data,[char(s) '.csv']));
if any(string(groups)=="model"),mechanical(get,folder,c,inputs);end
if any(string(groups)=="intervention"),intervention(get,folder,c);end
if any(string(groups)=="accuracy"),accuracy(get,folder,c);end
if any(string(groups)=="checks"),reservecharts(get,folder,c);end
if any(string(groups)=="selection"),archivepaths(get,folder,c);end
if any(string(groups)=="threshold"),selectiontest(get,folder,c);end
if any(string(groups)=="intervals"),intervalclassification(get,folder,c);end
if any(string(groups)=="contact"),compliance(get,folder,c);end
if any(string(groups)=="returns"),loadreturns(get,folder,c);end
if any(string(groups)=="composition"),mixtures(get,folder,c);end
if any(string(groups)=="windows"),engineering(get,folder,c);end
end
function t=lookup(path)
options=detectImportOptions(path,'TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
if any(string(options.VariableNames)=="case")
    options.VariableNames{strcmp(options.VariableNames,'case')}='run';
end
if (contains(path,'engineering')||contains(path,'challenge'))&&any(string(options.VariableNames)=="group")
 options=setvartype(options,'group','string');
end
t=readtable(path,options);
end
function f=sheet(n)
if nargin<1, n=4;end
h=6.88*n/2;
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 h],...
 'PaperUnits','centimeters','PaperSize',[18 h],'PaperPosition',[0 0 18 h],'Renderer','painters',...
 'DefaultTextFontName','Times New Roman','DefaultAxesFontName','Times New Roman','DefaultTextFontSize',9,'DefaultAxesFontSize',9);
end
function a=frame(f,i)
h=f.PaperSize(2);l=mod(i-1,2)*9;bt=h-ceil(i/2)*6.88;
a=axes(f,'Units','centimeters','Position',[1.73+l 1.315+bt 6.82 4.52],'Box','off','TickDir','out','LineWidth',.8,'FontSize',9,...
 'TickLength',[.018 .018],'XColor',[.14 .18 .24],'YColor',[.14 .18 .24],'YGrid','on','GridColor',[.86 .89 .925],...
 'GridAlpha',1,'GridLineStyle',':','LabelFontSizeMultiplier',1,'Layer','top');
hold(a,'on');
annotation(f,'textbox','Units','centimeters','Position',[l+.1 bt+5.93 .85 .61],...
 'String',['(' char(96+i) ')'],'LineStyle','none','FontName','Times New Roman','FontWeight','bold','FontSize',11,...
 'Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function h=series(a,x,y,col,style,m,stride,sz)
if nargin<7,stride=1;end
if nargin<8,sz=3.8;end
h=plot(a,x,y,'Color',col,'LineWidth',1.32,'LineStyle',style,'Marker',m,'MarkerSize',sz,...
 'MarkerFaceColor','w','MarkerIndices',1:stride:numel(x));
end
function h=dot(a,x,y,col,m,sz,fill)
if nargin<7,fill=col;end
h=plot(a,x,y,'LineStyle','none','Color',col,'LineWidth',1,'Marker',m,'MarkerSize',sz,'MarkerFaceColor',fill);
end
function key(a,handles,labels)
p=a.Position;
l=legend(a,handles,labels,'Location','northeast','Box','off','FontName','Times New Roman',...
 'FontSize',9,'AutoUpdate','off','Interpreter','tex');
l.ItemTokenSize=[14,8];a.Position=p;
end
function ship(f,dest,id)
drawnow;savefig(f,fullfile(dest,['Figure_' id '.fig']));close(f)
end
function h=ref(a,v)
h=yline(a,v,':','Color',[.29 .35 .43],'LineWidth',1.1,'Alpha',1);
end
function az(a,xx,yy)
set(a,'XTick',0:90:360,'XLim',[0 360]);xlabel(a,xx);ylabel(a,yy)
end
function label(a,xx,yy)
xlabel(a,xx);ylabel(a,yy)
end

function mechanical(get,folder,c,inputs)
A=get('loading/preload_source_288');F=get('engineering/record_selection');
P=get('engineering/window_samples');
f=sheet;a=frame(f,1);ids=["U","W45","W225"];col=[c.g;c.p;c.b];mk={'^','o','s'};sty={':','-','--'};
hs=gobjects(3,1);sz=[3.6 4.5 2.6];
for j=1:3
 u=sortrows(A(A.layout==ids(j)&A.group=="main",:),'angle_deg');
 assert(height(u)==24)
 hs(j)=series(a,u.angle_deg,u.SF1_N/1000,col(j,:),sty{j},mk{j},1,sz(j));
 if j==3,hs(j).MarkerFaceColor=c.b;end
end
az(a,'Main-bolt azimuth (°)','Equilibrated force (kN)');ylim(a,[160 705]);key(a,hs,cellstr(ids))
a=frame(f,2);sel=logical(F.selected);assert(nnz(sel)==7 && height(F)==342)
h1=dot(a,F.range_My_kNm(~sel)/1000,F.range_Mz_kNm(~sel)/1000,c.l,'.',6.5);
h2=dot(a,F.range_My_kNm(sel)/1000,F.range_Mz_kNm(sel)/1000,c.p,'d',4.5);
set(a,'XLim',[-5 305],'YLim',[-.35 17]);label(a,'Bending range (MN m)','Torsion range (MN m)');
key(a,[h1 h2],{'Other records','Seven medoids'})
t=P(P.dlc=="dlc1.2",:);tt=t.time_s-t.time_s(1);z=logical(t.use17);
assert(height(t)==81 && nnz(z)==17)
for j=1:2
 a=frame(f,j+2);if j==1, v=t.q;lab='Bending multiplier {\itq}';clr=c.b;space=[-3.8 -.4];
 else,v=t.Mz_kNm/1e3;lab='Torsion (MN m)';clr=c.t;space=[-3.2 3.2];end
 assert(min(v)>space(1)&&max(v)<space(2));
 h1=plot(a,tt,v,'Color',c.g,'LineWidth',1.25);
 h2=series(a,tt(z),v(z),clr,'--','o',1,3.85);
 set(a,'XLim',[-.065 4.065],'XTick',0:1:4,'YLim',space);label(a,'Time in window (s)',lab)
 key(a,[h1 h2],{'81 samples','17 knots'})
end
ship(f,folder,'3')
f=sheet(6);M=get('mechanics/forces');M=sortrows(M(M.run=="full"&startsWith(M.bolt,"M"),:),'angle');
x=M.angle;assert(height(M)==24);
a=frame(f,1);
h1=series(a,x,M.held/1e3,c.g,'-','o',1,5);
h2=series(a,x,M.locked/1e3,c.p,'--','s',1,3.2);
h3=plot(a,x,M.uniform/1000,':','Color',c.a,'LineWidth',1.3);
az(a,'Main-bolt azimuth (°)','Axial force (kN)');ylim(a,[225 710]);key(a,[h1 h2 h3],{'Hold','Retighten','Uniform'})
a=frame(f,2);G=get('mechanics/locations');G=G(G.run=="full",:);assert(height(G)==5358)
v=G.delta;
F=lookup(fullfile(inputs,'geometry','contact_faces.csv'));
[ok,ix]=ismember(F{:,{'n1','n2','n3','n4'}},G.node);
assert(height(F)==4754 && all(ok,'all') && numel(unique(ix(:)))==height(G))
xy=[G.x G.y]; X=G.x(ix);Y=G.y(ix);
area=abs(sum(X.*circshift(Y,[0 -1])-Y.*circshift(X,[0 -1]),2))/2;
avg=mean(v(ix),2);
assert(all(area>0) && abs(sum(area)-sum(G.weight))<=1e-7)
assert(abs(sum(area.*avg)-sum(G.weight.*v))<=1e-6)
edges=[-1 0 3 6 9 12 15 18];
cm=[227 237 243;176 219 237;121 197 228;58 164 214;17 126 188;2 89 152;7 54 106]/255;
colourIndex=discretize(avg,edges);
assert(all(isfinite(colourIndex)) && min(avg)<0 && max(avg)>15)
for j=1:size(cm,1)
 ii=colourIndex==j;assert(any(ii))
 patch(a,'Vertices',xy,'Faces',ix(ii,:),'FaceColor',cm(j,:),...
  'EdgeColor',cm(j,:),'LineWidth',.10,'UserData',[F.element(ii),avg(ii),area(ii)]);
end
axis(a,'equal');set(a,'XLim',[-770 770],'YLim',[-770 770],'XTick',[-700 0 700],'YTick',[-700 0 700],'YGrid','off');
label(a,'{\itx} (mm)','{\ity} (mm)');
a.Position=[10.29 15.075 4.81 4.52];
h1_vector_scale(f,[15.35 15.075 .32 4.52],[0 7],cm,'linear','Pressure change (MPa)');
set(f.CurrentAxes,'YTick',0:7,'YTickLabel',{'-1','0','3','6','9','12','15','18'},'TickLabelInterpreter','none');
text(a,0,0,'Retighten','HorizontalAlignment','center','VerticalAlignment','bottom','Color',c.k)
text(a,0,0,'minus hold','HorizontalAlignment','center','VerticalAlignment','top','Color',c.k)
a=frame(f,3);u=zeros(24,2);
for k=1:24
 take=G.nearest==M.bolt(k);
 u(k,:)=sum([G.delta(take) G.sector(take)].*G.weight(take),1)/1000;
end
h1=series(a,x,u(:,1),c.p,'-','s',1,5.2);h2=series(a,x,u(:,2),c.g,'--','o',1,3.5);
az(a,'Sector azimuth (°)','Normal force change (kN)');ylim(a,[-17 315]);key(a,[h1 h2],{'Coupled','Local addition'})
a=frame(f,4);E=get('mechanics/extrema');E=E(E.run=="full",:);m=E(E.arm=="H",:);r=E(E.arm=="R",:);
[ok,ia]=ismember(M.bolt,m.group);assert(all(ok));[ok,ib]=ismember(M.bolt,r.group);assert(all(ok));
h1=series(a,x,m.rangeMPa(ia),c.g,'-','o',1,5);h2=series(a,x,r.rangeMPa(ib),c.p,'--','s',1,3.2);
az(a,'Main-bolt azimuth (°)','Peak stress range (MPa)');ylim(a,[.5 1.48]);key(a,[h1 h2],{'Hold','Retighten'})
a=frame(f,5);U=get('mechanics/opposite');U=U(U.run=="full",:);u=U(U.arm=="H",:);v=U(U.arm=="R",:);
h1=series(a,u.angle,u.rangeMPa,c.g,'-','o',120,4.1);
h2=series(a,v.angle,v.rangeMPa,c.p,'--','s',120,3.6);
set(a,'XTick',-180:90:180,'XLim',[-185 185],'YLim',[0 .98])
label(a,'Material azimuth (°)','Bolt 05 stress range (MPa)');key(a,[h1 h2],{'Hold','Retighten'})
a=frame(f,6);g=["main","side","sector"];ap=E(E.arm=="adjustment",:);cl=[c.b;c.o;c.t];sym={'o','s','^'};
h=ref(a,1);hh=gobjects(3,1);
for j=1:3
 ratio=ap.rangeMPa(ap.group==g(j))/r.rangeMPa(r.group==g(j));
 plot(a,[j j],[1 ratio],'-','Color',cl(j,:),'LineWidth',1.5);
 hh(j)=dot(a,j,ratio,cl(j,:),sym{j},5.4);
end
set(a,'YScale','log','YMinorGrid','off','XTick',1:3,'XTickLabel',{'Main','Side','Weld'},'XLim',[.54 3.46],'YLim',[1.e-3 1.e3],'YTick',10.^(-3:3));
label(a,'Detail group','Adjustment / probe range');key(a,[hh;h],{'Main','Side','Weld','Parity'})
ship(f,folder,'4')
end

function z=num(t)
if isnumeric(t),z=t;else,z=str2double(string(t));end
end
function t=pathline(a,x)
t=nan(size(x));
for j=1:height(a)
 ids=(x>=a.low(j)-1e-8)&(x<=a.high(j)+1e-8);
 t(ids)=a.intercept(j)-a.rate(j)*x(ids);
end
assert(all(isfinite(t)));
end
function intervention(get,folder,c)
p=get('screen/section40');f=sheet(6);
a=frame(f,1);sel=p.phi>=-143.4&p.phi<=-139.6;xx=p.phi(sel);yy=1./p.prior(sel)-44520;
j=abs(xx/2.5-round(xx/2.5))<1e-10;assert(nnz(j)==2);
h1=plot(a,xx,yy,'-','LineWidth',1.5,'Color',c.b);
h2=dot(a,xx(j),yy(j),c.p,'s',5.5,'w');
[~,ix]=min(yy);h3=dot(a,xx(ix),yy(ix),c.b,'o',4.5);
set(a,'XLim',[-143.42 -139.58],'XTick',-143:-140,'YLim',[0 ceil(max(yy)/5)*5+1]);
label(a,'Azimuth on bolt 04 (°)','Prior limit minus 44,520 (blocks)');key(a,[h1 h2 h3],{'0.05° grid','2.5° grid','Grid minimum'})
a=frame(f,2);Q=get('actions/full_boundaries');Q=Q(Q.curve=="W3" & Q.rule=="finite" & Q.local==.0001,:);
D=get('actions/full_segments');D=D(D.curve=="W3"&D.rule=="finite",:);
clr=[c.b;c.t];mk={'o','s'};sty={'-','--'};vs=["normal","sector"];hs=gobjects(2,1);
for j=1:2
 w=Q(Q.view==vs(j),:);u=D(D.view==vs(j),:);
 x=sort(unique([44518:.003:w.R_end,w.R_end,w.R_to04,num(w.RHbelow_left),44519:44521]));
 y=pathline(u(u.arm=="R",:),x)./pathline(u(u.arm=="H",:),x);
 hs(j)=plot(a,x-44520,y,'Color',clr(j,:),'LineWidth',1.45,'LineStyle',sty{j});
 hit=(x==round(x))&(x>=44519);
 dot(a,x(hit)-44520,y(hit),clr(j,:),mk{j},6-j,clr(j,:));
 dot(a,x(end)-44520,y(end),clr(j,:),mk{j},6-j,'w');
end
set(a,'XLim',[-2.07 2.12],'XTick',-2:2,'YLim',[-.045 1.14]);
label(a,'Prior blocks minus 44,520','Retightened / held horizon');key(a,hs,{'Normal','Sector'})
a=frame(f,3);
u=Q(Q.view=="normal",:);v=Q(Q.view=="sector",:);
for j=1:2
 w=Q(Q.view==vs(j),:);
 z=[num(w.RHbelow_left) num(w.RHbelow_right);num(w.CR10_left) num(w.CR10_right);num(w.CH10_left) num(w.CH10_right)];
 for k=1:3
  y=4-k+.145*(3-2*j);
  hs(j)=series(a,z(k,:)-44520,[y y],clr(j,:),sty{j},mk{j},1,4.6);hs(j).LineWidth=1.8;
 end
end
set(a,'XLim',[-.5 5.1],'XTick',0:5,'YLim',[.56 3.96],'YTick',1:3,...
 'YTickLabel',{'C/H > 1.10','C/R > 1.10','R/H < 1'},'YGrid','off','XGrid','on')
label(a,'Prior blocks minus 44,520','');key(a,hs,{'Normal','Sector'})
a=frame(f,4);A=get('actions/charge_profile');A=A(A.run=="full"&A.n==44521,:);assert(all(A.eligible==1))
t=get('actions/charge_limits');t=t(t.run=="full"&t.n==44521,:);
for j=1:2
 s=A(A.view==vs(j),:);m=t.toLoss(t.view==vs(j));
 x=[s.factor;m];y=[num(s.ratio);1];[x,ord]=sort(x);y=y(ord);
 hs(j)=series(a,100*x,y,clr(j,:),sty{j},mk{j},4,5.8-j);
end
set(a,'XLim',[-2 102],'XTick',0:25:100,'YLim',[.37 1.1]);label(a,'Adjustment damage counted (%)','Retightened / held horizon')
key(a,hs,{'Normal','Sector'});
a=frame(f,5);
x0=get('bounds/full_joint');x1=get('bounds/prior_comparison');x2=get('bounds/prior_scales');
x0=x0(x0.mode=="quantized"&x0.view=="normal",:);
x1=x1(x1.scale=="absolute"&x1.view=="normal",:);
x2=x2(x2.scale=="fractionRounded"&x2.view=="normal",:);
[hit,I0]=ismember(44519:44521,x0.n);assert(all(hit))
[hit,I1]=ismember(44519:44521,x1.ref);assert(all(hit))
[hit,I2]=ismember(44519:44521,x2.ref);assert(all(hit))
rows={x0(I0,:),x1(I1,:),x2(I2,:)};clr2=[c.b;c.p;c.o];mr={'o','s','d'};
h=ref(a,1);hs=gobjects(3,1);
for j=1:3
    xx=(1:3)+.185*(j-2);v=rows{j};yy=[num(v.RHLo) num(v.RHHi)];
    assert(isequal(size(yy),[3 2])&&all(isfinite(yy),'all'))
    for k=1:3
        plot(a,[xx(k) xx(k)],yy(k,:),'-','LineWidth',1.,'Color',clr2(j,:));
        for l=1:2
            plot(a,xx(k)+[-.052 .052],yy(k,l)*[1 1],'-','LineWidth',1.,'Color',clr2(j,:));
        end
    end
    hs(j)=dot(a,xx,mean(yy,2),clr2(j,:),mr{j},4.7);
end
set(a,'XLim',[.47 3.53],'XTick',1:3,'XTickLabel',{'44,519','44,520','44,521'},'YLim',[.29 1.11],'YTick',.4:.2:1.0);
label(a,'Prior blocks on reference mesh','Retightened / held horizon')
key(a,[hs;h],{'Reference','Mesh, count','Mesh, fraction','Equal life'})
a=frame(f,6);
U=get('bounds/prior_perturbation');P=get('bounds/prior_scales');
x=44557:44560;hs=gobjects(2,1);h=ref(a,1);
for j=1:2
    V=U(U.scale=="integer"&U.view==vs(j),:);D=P(P.scale=="integer"&P.view==vs(j),:);
    [hit,k]=ismember(x,V.ref);assert(all(hit));V=V(k,:);
    [hit,k]=ismember(x,D.ref);assert(all(hit));D=D(k,:);
    v=[num(V.RHLo) num(V.RHHi)];z=[num(D.RHLo) num(D.RHHi)];
    assert(all(v(:,1)<=z(:,1))&&all(v(:,2)>=z(:,2)))
    xx=1:4;xx=xx+.19*(j-1.5);
    for k=1:4
        plot(a,[xx(k) xx(k)],v(k,:),'-','LineWidth',1.,'Color',clr(j,:));
        for t=1:2
          plot(a,xx(k)+[-.058 .058],v(k,t)*[1 1],'-','LineWidth',1.,'Color',clr(j,:));
        end
    end
    hs(j)=dot(a,xx,mean(z,2),clr(j,:),mk{j},4.5,'w');
end
set(a,'XLim',[.51 4.49],'XTick',1:4,'XTickLabel',{'44,557','44,558','44,559','44,560'},'YLim',[-.05 1.14],'YTick',0:.25:1.01);
label(a,'Prior blocks on modified mesh','Retightened / held horizon')
key(a,[hs;h],{'Normal','Sector','Equal life'});ship(f,folder,'9')
f=sheet;a=frame(f,1);
T=get('populations/critical_limits');T=T(T.arm=="R",:);names=["W3","F1"];cols=[c.b;c.g];
for j=1:2
 z=T(T.n==44000&T.bolt==names(j)&T.weld=="DNV_normal",:);
 y=[z.other_main z.side z.weld_horizon]/z.target_keep;
 hs(j)=dot(a,(1:3)+.08*(2*j-3),y,cols(j,:),mk{j},5.2,'w');
end
h=ref(a,1.1);set(a,'XLim',[.5 3.5],'YScale','log','YMinorGrid','off','YLim',[1e-6 15],'YTick',10.^(-6:2:1),'XTick',1:3,...
 'XTickLabel',{'Other main','Side','Weld'});
label(a,'Competing group','Horizon relative to bolt 04');key(a,[hs;h],{'W3','F1','Ratio 1.10'})
a=frame(f,2);E=get('populations/exclusion_cases');E=E(E.arm=="R"&E.bolt=="W3"&E.weld=="DNV_normal",:);
z=[43500 44000];cl=[c.b;c.o];
for j=1:2
 t=sortrows(E(E.n==z(j),:),'excluded_code');x=t.excluded_code+.075*(2*j-3);y=100*(num(t.gain)-1);
 for k=1:4, plot(a,[x(k) x(k)],[0 y(k)],'-','Color',cl(j,:),'LineWidth',1.35);end
 hs(j)=dot(a,x,y,cl(j,:),mk{j},4.8,'w');
end
set(a,'XLim',[-.47 3.47],'XTick',0:3,'XTickLabel',{'None','Side','Weld','Both'},'YLim',[-6 142]);
label(a,'Group excluded','Gain over retightening (%)');key(a,hs,{'43,500','44,000'})
a=frame(f,3);
for j=1:2
 z=T(T.n==44000&T.bolt=="W3"&T.weld=="DNV_"+vs(j),:);
 x=100*num(z.side_rate_fraction);y=100*num(z.weld_rate_fraction);
 hs(j)=plot(a,[0 x x],[y y 0],'LineWidth',1.6,'Color',clr(j,:),'LineStyle',sty{j});
 dot(a,x,y,clr(j,:),mk{j},5,'w');
end
set(a,'XLim',[0 .495],'YLim',[0 .55],'XTick',0:.1:.4,'YTick',0:.1:.5)
label(a,'Side-bolt rate retained (%)','Weld rate retained (%)');key(a,hs,{'Normal','Sector'})
a=frame(f,4);C=get('populations/clearance_curve');sz=gobjects(2,1);
for j=1:2
 z=C(C.n==44521&C.weld=="DNV_"+vs(j),:);
 q=T(T.n==44521&T.bolt=="W3"&T.weld=="DNV_"+vs(j),:);
 x=z.clear_ppm;y=100*(z.gain-1);
 hs(j)=plot(a,x,y,'LineWidth',1.55,'Color',clr(j,:),'LineStyle',sty{j});
 sz(j)=dot(a,1.e6*num(q.alpha_cap),max(y),clr(j,:),mk{j},5,'w');
end
h=ref(a,10);set(a,'XLim',[-.5 41],'XTick',0:10:40,'YLim',[-6 155])
label(a,'Prior damage removed from bolt 04 (ppm)','Gain over retightening (%)');
key(a,[hs;sz;h],{'Normal','Sector','Normal cap','Sector cap','10% gain'})
ship(f,folder,'10')
end

function accuracy(get,folder,c)
f=sheet;a=frame(f,1);
v=["normal" "sector"];mk={'o','s'};cc=[c.b;c.t];sty={'-','--'};hs=gobjects(2,1);
T=get('actions/full_actions');
for j=1:2
 x=T(T.curve=="W3" & T.rule=="finite" & T.view==v(j) & T.n==44521,:);
 assert(height(x)==8)
 yy=num(x.RH);
 hs(j)=series(a,1:8,yy,cc(j,:),sty{j},mk{j},1,6.2-j);
end
xticks(a,1:8);xticklabels(a,{'2.5','1.25','0.5','0.25','0.1','0.05','0.001','0.0001'})
set(a,'XTickLabelRotation',32,'XLim',[.65 8.45],'YLim',[.36 1.05]);
p=a.Position;a.Position=p+[0 .42 0 -.38];
label(a,'Angular step (°)','Retightened / held horizon');key(a,hs,{'Normal','Sector'})
a=frame(f,2);S=get('bounds/full_search');S=S(string(S.group)=="04"|string(S.group)=="4",:);assert(height(S)==20)
h1=series(a,S.level,S.priorHi-S.priorLo,c.b,'-','o',2,4);
q=get('bounds/full_joint');q=q(q.mode=="quantized" & q.n==44000 & q.view=="normal",:);
assert(height(q)==1);bound=q.priorHi-q.priorLo;
h2=plot(a,[0 19],bound*[1 1],'LineStyle','--','LineWidth',1.3,'Color',c.o);
set(a,'XLim',[-.7 19.7],'XTick',[0 4 8 12 16 19],'YScale','log','YLim',[3e-5 120],'YTick',10.^(-4:2:2));
label(a,'Number of bisections','Width of prior limit (blocks)');key(a,[h1 h2],{'Angle bound','With rounding at 19'})
a=frame(f,3);C=get('bounds/phase_window_rounded');labs=["DNV_normal","DNV_sector","IIW_sector"];
for j=1:3
 x=C(C.profile==labs(j),:);lo=x.startSuccess;hi=x.priorLo;
 xx=ceil(lo):floor(hi);y=4-j;
 h1=series(a,[lo hi]-44520,[y y],c.b,'-','o',1,5);
 h2=dot(a,xx-44520,y*ones(size(xx)),c.t,'s',4.25);
end
set(a,'XLim',[-4.4 5.12],'XTick',-4:2:4,'YTick',1:3,'YTickLabel',{'IIW sector','DNV sector','Normal'},...
 'YGrid','off','XGrid','on','YLim',[.5 3.9]);label(a,'Prior blocks minus 44,520','');
key(a,[h1 h2],{'All shifts','Integer'})
a=frame(f,4);C=get('readings/reading_limits');ss=gobjects(2,1);cc=[c.p;c.b];
for j=1:2
 z=C(C.centre==150*(2*j-3)&(C.mode=="seven"|C.mode=="seven_interval"),:);
 hs(j)=series(a,z.radius*1000,(z.ratioLo-1.1)*1e6,cc(j,:),sty{j},mk{j},1,5.2);
 z=C(C.centre==150*(2*j-3)&C.mode=="all_witness"&C.radius<.019,:);
 assert(height(z)==1);ss(j)=dot(a,z.radius*1e3,(z.ratioHi-1.1)*1e6,cc(j,:),mk{j},5);
end
ref(a,0);set(a,'XLim',[-.6 15.7],'XTick',0:3:15,'YLim',[-30 345]);
label(a,'Reading half-width (millidegrees)','Margin above 1.10 (millionths)')
key(a,[hs;ss],{'Seven, -150°','Seven, +150°','All, -150°','All, +150°'})
ship(f,folder,'S11')
precisionplot(get,folder,c)
end

function precisionplot(get,folder,c)
f=sheet(6); a=frame(f,1);
T=get('sensitivity/range_differences');
runs=["single","full","fine"]; n=3;labels={'Single','Double','Half step'};
if any(T.run=="tight"),runs=[runs,"tight"];labels=[labels,{'Tighter'}];n=n+1;end
if any(T.run=="coupled"),runs=[runs,"coupled"];labels=[labels,{'Mesh'}];n=n+1;end
if any(T.run=="slip"),runs=[runs,"slip"];labels=[labels,{'Slip'}];n=n+1;end
clr=[c.g;c.b;c.t;c.a;c.p;c.o];mk={'s','o','^','v','d','>'};
hs=gobjects(n,1);
for j=1:n
 z=T(T.point=="S59/590"&T.run==runs(j),:);assert(height(z)==1);
 if j==1
  x=1e6*(z.delta+[-1,1]*num(z.boundMPa));
  h1=series(a,x,[1 1],c.g,'-','|',1,6);
 end
 hs(j)=dot(a,z.delta*1e6,j,clr(j,:),mk{j},5.1);
end
h2=xline(a,0,':','Color',c.k,'LineWidth',1.1);h2.Alpha=1;
set(a,'YTick',1:n,'YTickLabel',labels,'YDir','reverse','YLim',[.6 n+.55],'YGrid','off','XGrid','on');
label(a,'Change in range on side bolt 59 (Pa)','');key(a,[h1 h2],{'Rounding span','Zero'})
a=frame(f,2);E=get('sensitivity/storage_example');
h0=ref(a,0);
h1=dot(a,E.forceEachN(E.ratioUpperPPM>=0)*1000,E.ratioUpperPPM(E.ratioUpperPPM>=0),c.b,'o',5.3,'w');
h2=dot(a,E.forceEachN(E.ratioUpperPPM<0)*1000,E.ratioUpperPPM(E.ratioUpperPPM<0),c.o,'s',5.4);
set(a,'XLim',[-1.25 16.25],'XTick',0:5:15,'YLim',[-36 48],'YTick',-30:15:45);
label(a,'Offset at each extremum (mN)','Upper gain bound (ppm)')
key(a,[h1 h2 h0],{'Candidate','Loss','Zero'})
a=frame(f,3);
P=get('sensitivity/precision');P=P(P.error_ppm==0 & P.n==44000,:);
for j=1:n
 t=P(P.run==runs(j),:);x=[1 2]+(j-(n+1)/2)*.115;z=[t.change_ppm(t.view=="normal") t.change_ppm(t.view=="sector")];
 for k=1:2
  plot(a,[x(k) x(k)],[0 z(k)],'-','Color',clr(j,:),'Linewidth',1.15);
 end
 hs(j)=dot(a,x,z,clr(j,:),mk{j},5.1,'w');
end
ref(a,0);a.YLim=[min(-22,1.1*min(P.change_ppm)) max(330,1.1*max(P.change_ppm))];set(a,'XLim',[.6 2.4],'XTick',1:2,'XTickLabel',{'Normal','Sector'});
label(a,'Toe assessment','Horizon change (ppm)');key(a,hs,labels)
a=frame(f,4);Y=get('sensitivity/joint_ratios');Y=Y(Y.run=="full",:);
X=[1 2];
width=@(t) [t(1) t(2)];
assert(Y.view(1)=="normal"&&Y.view(2)=="sector")
vertical1=width(Y.separateHiPPM-Y.separateLoPPM);
vertical2=width(Y.pairedHiPPM-Y.pairedLoPPM);
for j=1:2
 plot(a,X(j)+[-.105 .105],[vertical1(j) vertical2(j)],'-','Color',c.l,'LineWidth',1.25)
end
h1=dot(a,X-.105,vertical1,c.g,'d',5.1,'w');
h2=dot(a,X+.105,vertical2,c.b,'o',5.1);
set(a,'YScale','log','YLim',[.001 29],'YTick',10.^(-3:1:1),'XLim',[.65 2.35],'XTick',1:2,'XTickLabel',{'Normal','Sector'});
label(a,'Toe assessment','Width of gain bounds (ppm)')
key(a,[h1 h2],{'Separate','Paired'})
B=get('sensitivity/adverse_ranges');M=get('sensitivity/stress_margin');
B=B(B.run=="full" & B.mode=="quantized",:);M=M(M.run=="full" & M.mode=="quantized",:);
views=["normal","sector"];cl=[c.b;c.t];styles={'-','--'};mrk={'o','s'};
for pane=1:2
 a=frame(f,pane+4);hs=gobjects(2,1);h0=ref(a,0);
 for j=1:2
  if pane==1
   t=B(B.n==44000&B.view==views(j)&B.errorPPM<=50,:);u=M(M.n==44000&M.view==views(j),:);
   x=[t.errorPPM;u.signMarginPPM];y=[(t.lower-1)*1e6;0];
  else
   t=B(B.n==44521&B.view==views(j),:);u=M(M.n==44521&M.view==views(j),:);
   t=t(t.errorPPM==0|t.errorPPM>=5000,:);
   x=[t.errorPPM;u.signMarginPPM]*1e-4;y=[(t.upper-1)*100;0];
  end
  [x,id]=sort(x);
  hs(j)=series(a,x,y(id),cl(j,:),styles{j},mrk{j},1,4);
  dot(a,u.signMarginPPM*(1*(pane==1)+.0001*(pane==2)),0,cl(j,:),mrk{j},4.4);
 end
 if pane==1
  set(a,'XLim',[-2 52],'YLim',[-460 400]);label(a,'Stress perturbation per arm (ppm)','Lower horizon change (ppm)')
 else
  set(a,'XLim',[-.4 10.4],'YLim',[-64 106]);label(a,'Stress perturbation per arm (%)','Upper horizon change (%)')
 end
 key(a,[hs;h0],{'Normal','Sector','Equal horizons'})
end
ship(f,folder,'S12')
end
function reservecharts(get,folder,c)
f=sheet;
a=frame(f,1);T=get('extremes/peak_trace');T=T(T.run=="full",:);x=T(T.arm=="R",:);y=T(T.arm=="H",:);
h1=series(a,y.frame+5,y.sigma,c.g,'-','o',1,4.25);
h2=series(a,x.frame,x.sigma,c.p,'--','s',1,4.25);
top=max(x.sigma);ix=find(x.sigma==top,1);
h3=dot(a,x.frame(ix),top,c.o,'^',5.5);
set(a,'XTick',[0 2 4 5 7 9 11 13],'XLim',[-.48 13.48],'YLim',[140 430],'YTick',150:50:400)
key(a,[h1 h2 h3],{'Hold','Retighten','Peak'})
label(a,'State along the load path','Stress on bolt 04 (MPa)')
a=frame(f,2);Q=get('extremes/force_components');Q=Q(Q.run=="full"&num(Q.bolt)==4,:);
h1=series(a,Q.section,Q.upper,c.p,'-','s',1,4.2);
h2=series(a,Q.section,Q.axial,c.g,':','^',1,4.2);
h3=series(a,Q.section,Q.lower,c.b,'--','o',1,4.2);
set(a,'XLim',[30.6 40.4],'YLim',[189.17 190.25],'XTick',31:40,'YTick',189.2:.2:190.2);
label(a,'Section of bolt 04','Adjustment stress increase (MPa)');key(a,[h1 h2 h3],{'Maximum','Axial','Minimum'})
a=frame(f,3);arms=["normal","sector"];cl=[c.b;c.t];sty={'-','--'};mk={'o','s'};h=gobjects(2,1);
for j=1:2
 if j==1,W=get('actions/full_boundaries');else,W=get('actions/closed_boundaries');end
 W=W(W.rule=="finite"&W.local==1e-4&W.curve=="W3",:);
 for k=1:2
  t=W(W.view==arms(k),:);
  l=1.e6*(1-[num(t.RHbelow_left) t.R_end]/t.prior_end);
  y=3-j+.12*(3-2*k);
  h(k)=series(a,l,[y y],cl(k,:),sty{k},mk{k},1,5.1);
  h(k).LineWidth=1.65;
  xx=ceil(num(t.RHbelow_left)):floor(t.R_end);
  h3=dot(a,(1-xx/t.prior_end)*1e6,repmat(y,size(xx)),c.o,'d',4.5);
 end
end
set(a,'XLim',[50 116],'XTick',50:10:110,'YLim',[.55 3.06],'YTick',1:2,'YTickLabel',{'Cyclic','Open'},'YGrid','off','XGrid','on')
label(a,'Prior damage reserve (ppm)','');key(a,[h;h3],{'Normal','Sector','Integer'})
a=frame(f,4);T=get('extremes/reserve_inversion');T=T(T.run=="full"&T.ppm>=10,:);
R=get('extremes/reserve_thresholds');R=R(R.run=="full"&R.mode=="quantized" & R.prior=="open",:);
h1=series(a,T.ppm,T.neededMPa,c.b,'-','o',15,4);
h2=dot(a,1.e6*R.hiReserve,R.criticalMPa,c.t,'s',5);
h3=ref(a,min(Q.lower));set(a,'XLim',[0 188],'YLim',[48 315],'XTick',0:30:180,'YTick',50:50:300);
label(a,'Prior damage reserve (ppm)','Required range (MPa)')
key(a,[h1 h2 h3],{'Required','Integer','Minimum applied'})
ship(f,folder,'S13')
f=sheet;S=get('extremes/stud_components');
a=frame(f,1);
x=S.nominalAxial;y=S.nominalFlexural;
h0=plot(a,[40,164],[40,164],':','Color',c.g,'LineWidth',1.15);
h1=dot(a,x-S.residualAxial,x,c.b,'o',5.5,'w');
h2=dot(a,y-S.residualFlexural,y,c.t,'s',4.6,'w');
set(a,'XLim',[38 166],'YLim',[38 166],'XTick',40:20:160,'YTick',40:20:160);
label(a,'Published range (MPa)','Recovered range (MPa)')
key(a,[h1 h2 h0],{'Axial','Bending','Parity'})
a=frame(f,2);xx=num(extractAfter(S.stud,"S"))+.135*(S.stage-1);
h1=dot(a,xx-.085,S.residualAxial./S.toleranceAxial,c.b,'o',4.5,'w');
h2=dot(a,xx+.085,S.residualFlexural./S.toleranceFlexural,c.t,'s',4,'w');
h0=ref(a,1);ref(a,-1);
set(a,'XTick',1:12,'XLim',[.48 12.6],'YTick',-1:.5:1,'YLim',[-1.16 1.64])
label(a,'Specimen','Residual / rounding allowance')
key(a,[h1 h2 h0],{'Axial','Bending','Limits'})
a=frame(f,3);A=get('extremes/gauge_values');A=A(A.run=="full",:);
h1=series(a,A.phase,A.strain1,c.b,'-','o',1,4.7);
h2=series(a,A.phase,A.strain2,c.t,'--','s',1,4.7);
h3=series(a,A.phase,A.strain3,c.p,':','^',1,4.7);
set(a,'XTick',0:15:105,'YLim',[919.5 921.8],'XLim',[-5 110]);yticks(a,919.5:.5:921.5);
label(a,'First sensor angle (°)','Strain increment (microstrain)')
key(a,[h1 h2 h3],{'First','Second','Third'})
a=frame(f,4);
A=get('extremes/gauge_limits');A=A(A.run=="full",:);B=get('extremes/three_gauges');B=B(B.run=="full",:);
h1=series(a,A.incrementMicrostrain,A.guaranteedMPa,c.b,'-','o',16,4.2);
h2=ref(a,B.required);
h3=dot(a,B.incrementBoundMicrostrain,B.required,c.o,'d',5.5);
set(a,'XLim',[-.3 8.3],'YLim',[186.5 190.55],'XTick',0:2:8,'YTick',187:190);
label(a,'Error bound (microstrain)','Stress range (MPa)')
key(a,[h1 h2 h3],{'Lower bound','Required','Equality'})
ship(f,folder,'S14')
end
function lab=loadnames(names)
lab=cellstr(erase(names,"dlc"));
end
function sampleaxis(a,labels,inside,span)
set(a,'XLim',[.46 7.54],'XTick',1:7,'XTickLabel',labels,'XTickLabelRotation',0)
a.YLim=span;
label(a,'Design load case',inside)
end
function h=sevenpoints(a,y,c,m,offset)
h=dot(a,(1:7)+offset,y,c,m,4.8,'w');
end
function archivepaths(get,folder,c)
f=sheet;
A=get('engineering/span_summary');B=get('engineering/hull_samples');
H=get('engineering/hull');D=get('engineering/span_records');K=get('engineering/window_error');
lab=loadnames(A.dlc);
a=frame(f,1);
h1=dot(a,B.q(B.vertex==0),B.torsion_MNm(B.vertex==0),c.l,'.',3.6);
h2=dot(a,B.q(B.vertex==1),B.torsion_MNm(B.vertex==1),c.b,'o',3.5,'w');
h3=plot(a,H.q([1:end 1]),H.torsion_MNm([1:end 1]),'Color',c.g,'LineWidth',1.14);
set(a,'XLim',[-4.13 3.6],'YLim',[-4.87 4.91],'XTick',-4:3,'YTick',-4:2:4);
label(a,'Bending multiplier','Torsion (MN m)')
key(a,[h1 h2 h3],{'Omitted','Retained','Hull'})
a=frame(f,2);
for i=1:7
 y=sort(D.scoreMax(D.dlc==A.dlc(i)));
 off=linspace(-.2,.2,numel(y));
 h1=dot(a,i+off,y,c.l,'.',4.5);
end
h2=sevenpoints(a,A.scoreMedian,c.g,'s',-.05);
h3=sevenpoints(a,A.medoidScore,c.b,'d',.05);
sampleaxis(a,lab,'Combined span score',[-.07 2.50]);
key(a,[h1 h2 h3],{'Records','Median','Selected'})
a=frame(f,3);
y1=100*K.max_rel_My(K.knots==17);y2=100*K.max_rel_Mz(K.knots==17);
h1=sevenpoints(a,y1,c.b,'o',-.083);h2=sevenpoints(a,y2,c.t,'s',.083);
h3=sevenpoints(a,100*K.max_rel_My(K.knots==9),c.b,'^',-.083);
h4=sevenpoints(a,100*K.max_rel_Mz(K.knots==9),c.t,'v',.083);
sampleaxis(a,lab,'Maximum error (% of range)',[-.7 26.4]);
key(a,[h1 h2 h3 h4],{'Bending, 17','Torsion, 17','Bending, 9','Torsion, 9'})
a=frame(f,4);
for i=1:7
 h0=plot(a,i+[0,0],100*[A.minFraction(i),A.maxFraction(i)],'-','LineWidth',1.2,'Color',c.l);
end
h1=sevenpoints(a,100*A.recordMean,c.b,'o',0);
h2=sevenpoints(a,100*A.insideSix17/17,c.t,'s',.125);
sampleaxis(a,lab,'In-hull states (%)',[-5 108]);
set(a,'YTick',0:20:100);
key(a,[h0 h1 h2],{'Range','Mean','Held-out case'})
ship(f,folder,'S15')
end
function w=edges(y,pad,zero)
if nargin<3,zero=false;end
if zero,y=[y(:);0];end
assert(all(isfinite(y(:))))
lo=min(y(:));hi=max(y(:));width=max(hi-lo,max(abs(y(:)))*.08);
if width<1e-14,width=1;end
w=[lo-.12*width hi+pad*width];
end
function p=logends(y)
assert(all(y(:)>0))
p=[10^floor(log10(min(y(:)))-.05) 10^ceil(log10(max(y(:)))+.075)];
end
function xy=boxat(a,Y,col,marker,ofs,filled)
if nargin<6,filled=false;end
x=(1:7)+ofs;
for i=1:7
  plot(a,[x(i) x(i)],Y(i,:),'-','LineWidth',1.15,'Color',col);
  plot(a,x(i)+[-.052 .052],[1 1]*Y(i,1),'-','LineWidth',.95,'Color',col);
  plot(a,x(i)+[-.052 .052],[1 1]*Y(i,2),'-','LineWidth',.95,'Color',col);
end
if filled,face=col;else,face='w';end
xy=dot(a,x,mean(Y,2),col,marker,4.3,face);
end
function engineering(get,folder,c)
D=get('engineering/span_summary');labels=loadnames(D.dlc);
P=get('engineering/window_samples');P=P(P.dlc==D.dlc(1),:);
A=get('engineering/window_comparisons');A=A(A.view=="normal"&A.knots==17,:);
W=get('engineering/window_limits');W=W(W.view=="normal"&W.knots==17,:);
assert(isequal(W.dlc,D.dlc))
B=get('engineering/window_differences');B=B(B.mode=="quantized",:);
L=get('extremes/registration_independent');L=L(L.mode=="quantized"&L.prior=="open"&L.view=="normal",:);
T=get('engineering/spectrum_limits');T=T(T.view=="sector"&T.model=="paired",:);
assert(height(T)==342*3)
f=sheet;a=frame(f,1);
y=P.My_kNm/1000;x=P.Mz_kNm/1000;u=P.use17==1;
h1=series(a,y,x,c.g,'-','.',1,4.5);
h2=series(a,y(u),x(u),c.b,'--','o',1,4.1);
h3=dot(a,y(1),x(1),c.o,'s',5);
set(a,'XLim',[34 130],'YLim',[-2.97 2.98],'XTick',40:20:120,'YTick',-2:1:2)
label(a,'Bending moment (MN m)','Torque (MN m)')
key(a,[h1 h2 h3],{'81 samples','17 knots','Start'})
a=frame(f,2);
v=nan(7,6);bolt=nan(7,1);peak=bolt;globalMax=bolt;
for i=1:7
 q=A(A.dlc==D.dlc(i),:);g=num(q.group);v(i,:)=q.rel(~isnan(g))'*100;
 bolt(i)=q.rel(g==4)*100;peak(i)=q.rel(q.group=="adjusted")*100;globalMax(i)=q.rel(q.group=="main")*100;
 h0=plot(a,i+[0 0],[-max(v(i,:)) -min(v(i,:))],'-','Color',c.l,'LineWidth',3.1);
end
assert(all([v(:);peak;bolt;globalMax]<0))
h1=sevenpoints(a,-bolt,c.b,'o',-.101);h2=sevenpoints(a,-peak,c.p,'s',.101);
h3=sevenpoints(a,-globalMax,c.t,'d',0);
sampleaxis(a,labels,'Peak range reduction (%)',[.011 45])
set(a,'YScale','log','YTick',[.02 .05 .1 .2 .5 1 2 5 10 20],'YTickLabel',{'0.02','0.05','0.1','0.2','0.5','1','2','5','10','20'},'YMinorTick','off')
key(a,[h0 h1 h2 h3],{'Six bolts','Bolt 04','Peak of six','Peak of 24'})
a=frame(f,3);
low=NaN(7,1);hi=low;
for i=1:7
 ax=L(L.run==W.run(i),:);assert(height(ax)==1)
 low(i)=ax.lossLo;hi(i)=ax.lossHi;
 h0=plot(a,[i i],[low(i) hi(i)],'-','Color',c.l,'LineWidth',2.4);
end
C=get('extremes/peak_charges');alone=C.adjBlocks(C.run=="full");
h1=sevenpoints(a,W.loss,c.p,'s',0);h2=ref(a,alone);uistack(h1,'top');
sampleaxis(a,labels,'Loss in prior capacity (blocks)',edges([low;hi;alone],.39))
key(a,[h0 h1 h2],{'Any alignment','Aligned','Adjustment alone'})
a=frame(f,4);
X=get('engineering/continuation_large');
Y=windowset(X,44521,"normal");
h0=ref(a,1);
h1=boxat(a,[Y.RHlo Y.RHhi],c.o,'s',-.122,true);
h2=boxat(a,[Y.CHlo Y.CHhi],c.t,'o',.122,false);
sampleaxis(a,labels,'Horizon / held horizon',[.182 7.8])
set(a,'YScale','log','YTick',[.25 .5 1 2 4],'YTickLabel',{'0.25','0.5','1','2','4'},'YMinorTick','off')
key(a,[h1 h2 h0],{'Retighten','Clear and retighten','Hold'})
ship(f,folder,'11')
loadings(get,folder,c,D,labels,A,W,B)
transientplots(get,folder,c,D,labels)
frequencytest(get,folder,c,D,labels)
resolutionchart(get,folder,c)
conditional(get,folder,c,D,labels)
if isfile(fullfile(fileparts(fileparts(mfilename('fullpath'))),'..','Derived','challenge','uniform_limits.csv'))
 severe(get,folder,c,D,labels)
end
end
function loadings(get,folder,c,D,labels,A,W,B)
f=sheet;
a=frame(f,1);
g=["main" "side" "normal"];col=[c.p;c.o;c.b;c.t];markers={'^','s','o','d'};
Q=get('engineering/window_comparisons');hs=gobjects(4,1);
y=NaN(7,4);
for j=1:4
 if j<4,t=A(A.group==g(j),:);else,t=Q(Q.knots==17&Q.view=="sector"&Q.group=="sector",:);end
 assert(isequal(t.dlc,D.dlc))
 y(:,j)=t.held;
 hs(j)=sevenpoints(a,t.held,col(j,:),markers{j},(j-2.5)*.20);
end
sampleaxis(a,labels,'Window stress range (MPa)',logends(y));a.YScale='log';
key(a,hs,{'Main bolts','Side bolts','Toe normal','Toe sector'})
a=frame(f,2);C=get('extremes/peak_charges');C=C(ismember(C.run,W.run),:);assert(isequal(C.run,W.run))
h1=sevenpoints(a,asinh(C.extraPeak/.01),c.p,'s',0);
h0=ref(a,0);
sampleaxis(a,labels,'Extra stress range (MPa)',[-.65 7.45]);set(a,'YTick',asinh([0 .01 .1 1 3]/.01),'YTickLabel',{'0','0.01','0.1','1','3'})
key(a,[h1 h0],{'Section 40','Adjustment alone'})
a=frame(f,3);
values=NaN(7,4);widths=values;
for j=1:7
 order=["postBenefit","windowBenefit","loss","opCost"];
 for i=1:4
  v=B(B.run==W.run(j)&B.effect==order(i),:);
  assert(height(v)==1);
  if i<=2
   values(j,i*2-1:i*2)=1e6*[v.bufferedLo v.bufferedHi];
  else
   widths(j,(i-3)*2+1:(i-3)*2+2)=[v.independentHi-v.independentLo v.bufferedHi-v.bufferedLo];
  end
 end
end
yy=asinh(values/1.e-4);
h1=boxat(a,yy(:,1:2),c.p,'s',-.1);
h2=boxat(a,yy(:,3:4),c.b,'o',.1);h3=ref(a,0);
sampleaxis(a,labels,'Change in capacity (blocks)',[-4.4 15.8])
set(a,'YTick',asinh([-10 0 10 1.e3 1.e5]),'YTickLabel',{'-10^{-9}','0','10^{-9}','10^{-7}','10^{-5}'})
key(a,[h1 h2 h3],{'From lock','From first knot','Zero'})
a=frame(f,4);
for i=1:7
 plot(a,i+[-.095 .095],widths(i,1:2),'-','Color',c.l,'LineWidth',1.05);
end
h1=sevenpoints(a,widths(:,1),c.g,'d',-.095);h2=sevenpoints(a,widths(:,2),c.b,'o',.095);
sampleaxis(a,labels,'Width of loss bounds (blocks)',logends(widths(:,1:2)));a.YScale='log';
key(a,[h1 h2],{'Separate','Paired'})
ship(f,folder,'S16')
end
function frequencytest(get,folder,c,D,labels)
f=sheet;
F=get('engineering/fibre_series');
P=get('engineering/fibre_test');Q=get('engineering/density_stresses');A=["H" "R"];col=[c.g;c.p];marker={'o','s'};
for j=1:2
 a=frame(f,j);
 x=F(F.dlc==D.dlc(1)&F.model=="synchronous"&F.arm==A(j),:);
 z=F(F.dlc==D.dlc(1)&F.model=="bending"&F.arm==A(j),:);
 assert(height(x)==81&&height(z)==81)
 time=(x.idx-1)*.05;k=x.knot==1;
 tr=Q(Q.arm==A(j)&Q.knots==81,:);
 assert(height(tr)==81 && sum(k)==17)
 v=z.estimatedMPa-tr.denseMPa;w=x.estimatedMPa-tr.denseMPa;
 assert(all(abs(v)<.069)&&all(abs(w)<.069))
 h0=ref(a,0);
 h1=series(a,time,v,c.o,'--',marker{j},1,4.0);h1.MarkerIndices=find(k);
 h2=series(a,time,w,c.b,'-',marker{j},1,4.0);h2.MarkerIndices=find(k);
 set(a,'XLim',[-.12 4.12],'XTick',0:4,'YLim',[-.07 .083],'YTick',-.06:.03:.06)
 label(a,'Time in window (s)','Signed stress error (MPa)')
 if j==1,tag=', H';else,tag=', R';end
 key(a,[h1 h2 h0],{['Bending' tag],['Both' tag],'Zero'})
end
a=frame(f,3);hs=gobjects(4,1);cond=["bending","synchronous"];col=[c.o;c.b];off=[-.17 .06];
for i=1:2
 for j=1:2
  y=P(P.arm==A(j)&P.model==cond(i),:);assert(isequal(y.dlc,D.dlc))
  hs(2*i+j-2)=sevenpoints(a,y.rmsMPa,col(i,:),marker{j},off(i)+(j-1)*.115);
 end
end
sampleaxis(a,labels,'RMS stress error (MPa)',logends(P.rmsMPa));a.YScale='log';
key(a,hs,{'Bending, H','Bending, R','Both, H','Both, R'})
a=frame(f,4);
v=get('engineering/fibre_comparison');assert(isequal(v.dlc,D.dlc))
y=asinh([v.bending17-v.vertex v.synchronous17-v.vertex v.synchronous81-v.synchronous17]*1.e11);
h1=sevenpoints(a,y(:,1),c.o,'s',-.198);
h2=sevenpoints(a,y(:,2),c.b,'o',0);h3=sevenpoints(a,y(:,3),c.t,'^',.198);
h0=ref(a,0);
sampleaxis(a,labels,'Difference (blocks)',[-21.5 29.5])
set(a,'YTick',asinh([-1.e8 -1.e4 -1 0 1 1.e4 1.e8]),'YTickLabel',{'-10^{-3}','-10^{-7}','','0','','10^{-7}','10^{-3}'})
key(a,[h1 h2 h3 h0],{'Bending','Both','81 vs 17','Zero'})
ship(f,folder,'S18')
end
function conditional(get,folder,c,D,labels)
f=sheet;
a=frame(f,1);T=get('engineering/record_error');
stamps={'o','s','d','^','v'};clr=[c.p;c.g;c.o;c.b;c.t];hs=gobjects(6,1);
groups=["04","other","side","normal","sector"];
for i=1:5
 if i==1,mask=num(T.group)==4;else,mask=T.group==groups(i);end
 z=T(mask&T.model=="paired",:);
 assert(isequal(z.dlc,D.dlc));
 hs(i)=sevenpoints(a,z.testErrorMPa,clr(i,:),stamps{i},(i-3)*.181);
end
span=logends(T.testErrorMPa(T.model=="paired"));
sampleaxis(a,labels,'Peak stress error (MPa)',span)
a.YScale='log';key(a,hs(1:5),{'Bolt 04','Other main','Side','Normal','Sector'})
a=frame(f,2);
h0=ref(a,1);C=T(T.model=="paired",:);
K=T(T.model=="bending",:);assert(isequal(C.group,K.group)&isequal(C.dlc,K.dlc))
v0=C.testErrorMPa./C.innerMPa;v1=K.testErrorMPa./K.innerMPa;
for j=1:7
 p=C.dlc==D.dlc(j);
 x=j-.115;w=v1(p);plot(a,[x x],[min(w) max(w)],'-','LineWidth',1.12,'Color',c.o);h1=dot(a,x,median(w),c.o,'s',4.8,'w');
 x=j+.115;w=v0(p);plot(a,[x x],[min(w) max(w)],'-','LineWidth',1.12,'Color',c.b);h2=dot(a,x,median(w),c.b,'o',4.8,'w');
end
sampleaxis(a,labels,'Test error / inner maximum',logends([1;v0;v1]));a.YScale='log';
key(a,[h1 h2 h0],{'Bending','Both moments','Equality'})
a=frame(f,3);
U=get('engineering/record_indicators');Y=U(U.view=="sector"&U.model=="paired",:);
P=get('engineering/spectrum_limits');S=P(P.view=="sector"&P.model=="paired",:);
assert(isequal(Y.member,S.member)&isequal(Y.n,S.n))
ages=44522:44524;nums=[];
for j=1:3
 y=Y(Y.n==ages(j),:);assert(height(y)==342);
 nums(j,:)=[sum(y.countFactor>1) sum(y.observedRatio<1) sum(y.twiceRatio<1) sum(y.innerRatio<1)];
end
kcol=[c.g;c.b;c.t;c.p];km={'d','o','^','s'};
for i=1:4
 hs(i)=sevenunit(a,ages-44520+(i-2.5)*.127,nums(:,i),kcol(i,:),km{i});
end
set(a,'XLim',[1.48 4.52],'XTick',2:4,'YLim',[125 372],'YTick',[150 200 250 300 342]);
label(a,'Prior blocks minus 44,520','Records meeting bound')
key(a,hs(1:4),{'Count alone','Variation','Twice error','Inner error'})
a=frame(f,4);line={'-','--',':'};m={'o','s','^'};C=[c.b;c.t;c.o];maxX=1;Y=S;
for j=1:3
 x=sort(Y.factor(Y.n==ages(j)));maxX=max(maxX,x(end));
 [u,~,ii]=unique(x);loss=cumsum(accumarray(ii,1));xx=[0;repelem(u,2)];yy=[342;reshape([342-[0;loss(1:end-1)],342-loss]',[],1)];
 id=xx>0;
 xx=xx(id);yy=yy(id);
 if xx(1)<.1
  q=find(xx>=.1,1);
  xx=xx(q:end);yy=yy(q:end);
 end
 hs(j)=series(a,[.1;xx],[yy(1);yy],C(j,:),line{j},m{j},83,4.1);
end
h0=xline(a,1,':','Color',c.g,'LineWidth',1.2);h0.Alpha=1;
set(a,'XScale','log','XLim',[.079,1.33*maxX],'YLim',[-13 368],'YTick',[0 100 200 300 342])
a.XTick=[.1 1 10 100];a.XMinorTick='off';label(a,'Multiplier on the test error','Records meeting bound')
key(a,[hs(1:3);h0],{'44,522','44,523','44,524','Unit scale'})
ship(f,folder,'S20')
end
function h=sevenunit(a,x,y,colour,style)
h=dot(a,x(:),y(:),colour,style,5.2,'w');
end

function transientplots(get,folder,c,D,labels)
T=get('engineering/transient_joints');
F=get('engineering/fibre_components');
cases="D"+string(1:7);
mask=ismember(T.run,cases)&T.view=="sector";
X=T(mask&T.n==44000,:);Y=T(mask&T.n==44521,:);Z=T(mask&T.n==44522,:);
assert(isequal(X.run,cases')&&isequal(Y.run,cases')&&isequal(Z.run,cases'))
f=sheet(6);a=frame(f,1);
A=[X.holdLo X.holdHi];B=[Y.holdLo Y.holdHi];
h1=boxat(a,A,c.b,'o',-.12);h2=boxat(a,B,c.o,'s',.12,true);
sampleaxis(a,labels,'Fraction consumed under holding',logends([A;B]));a.YScale='log';a.YTick=10.^(-10:-5);
key(a,[h1 h2],{'44,000','44,521'})
a=frame(f,2);
W=T(ismember(T.run,cases)&T.view=="normal"&T.n==44000,:);
assert(isequal(W.run,cases'))
contrast=@(q)1e6*([q.pairedLow q.pairedHigh]-1);
P=contrast(W);S=contrast(X);
h1=boxat(a,asinh(P),c.b,'o',-.115);
h2=boxat(a,asinh(S),c.t,'s',.115,true);
h0=ref(a,0);
sampleaxis(a,labels,'Change from lock (ppm)',[-14.8 11.5])
set(a,'YTick',asinh([-1e5 -1e3 -10 0 10 1e3]),'YTickLabel',{'-10^{5}','-10^{3}','-10','0','10','10^{3}'})
key(a,[h1 h2 h0],{'Normal','Sector','Zero'})
a=frame(f,3);
V=T(ismember(T.run,cases)&T.view=="normal"&T.n==44521,:);
assert(isequal(V.run,cases'))
P=contrast(V);S=contrast(Y);
h1=boxat(a,asinh(P),c.b,'o',-.115);h2=boxat(a,asinh(S),c.t,'s',.115,true);h0=ref(a,0);
sampleaxis(a,labels,'Change from lock (ppm)',[-14.8 11.5])
set(a,'YTick',asinh([-1e5 -1e3 -10 0 10 1e3]),'YTickLabel',{'-10^{5}','-10^{3}','-10','0','10','10^{3}'})
key(a,[h1 h2 h0],{'Normal','Sector','Zero'})
a=frame(f,4);
A=[Y.totalLo Y.totalHi];B=[Z.totalLo Z.totalHi];
h1=boxat(a,A,c.b,'o',-.12);h2=boxat(a,B,c.o,'s',.12,true);h0=ref(a,1);
sampleaxis(a,labels,'Fraction including adjustment',edges([A;B],.40))
key(a,[h1 h2 h0],{'44,521','44,522','Limit'})
a=frame(f,5);
t=F(F.point=="TC1-18/0"&F.knots==17&F.scope=="locked",:);assert(isequal(t.dlc,D.dlc))
d=1000*[t.first t.second t.third t.rangeChange];
h1=sevenpoints(a,d(:,1),c.b,'o',-.327);
h2=sevenpoints(a,d(:,2),c.p,'d',-.109);
h3=sevenpoints(a,d(:,3),c.t,'^',.109);
h4=sevenpoints(a,d(:,4),c.o,'s',.327);h0=ref(a,0);
sampleaxis(a,labels,'Change in toe range (kPa)',edges(d,.48,true));
key(a,[h1 h2 h3 h4 h0],{'Normal','Parallel','Shear','Sum','Zero'})
a=frame(f,6);
d=1.e6*[t.halfChange t.remaining t.relative];
h1=sevenpoints(a,d(:,1),c.b,'o',-.226);h2=sevenpoints(a,d(:,2),c.t,'^',0);h3=sevenpoints(a,d(:,3),c.o,'s',.226);h0=ref(a,0);
sampleaxis(a,labels,'Change in toe damage (ppm)',edges(d,.48,true));
key(a,[h1 h2 h3 h0],{'Span','Remainder','All','Zero'})
ship(f,folder,'S17')
end
function resolutionchart(get,folder,c)
Y=get('engineering/density_stresses');D=get('engineering/density_directions');
Q=get('engineering/density_models');f=sheet;a=frame(f,1);
col=[c.g;c.p;c.b];mk={'s','^','o'};hs=gobjects(3,1);lines={'--',':','-'};
z=[81 17 9];span=[];
for j=1:3
 v=Y(Y.knots==z(j)&Y.arm=="H",:);
 w=Y(Y.knots==z(j)&Y.arm=="R",:);
 assert(height(v)==z(j) && isequal(v.sample,w.sample));
 x=(v.sample-1)*.05;d=w.computedMPa-v.computedMPa;span=[span;d];
 hs(j)=series(a,x,d,col(4-j,:),lines{4-j},mk{4-j},max(1,floor(z(j)/16)),3.8+.7*(j-1));
end
set(a,'XLim',[-.12 4.12],'XTick',0:4,'YLim',edges(span,.34));
label(a,'Time in window (s)','Stress difference (MPa)');key(a,hs,{'81 knots','17 knots','9 knots'})
a=frame(f,2);
q=Q(Q.region=="omitted",:);
assert(height(q)==4 && all(q.n==64));
rr=[];yy=[];
for arm=["H","R"]
 for model=["bending","synchronous"]
  entry=q(q.model==model&q.arm==arm,:);assert(height(entry)==1)
  rr=[rr;entry.rmsMPa];yy=[yy;entry.maxMPa];
 end
end
for j=1:4,plot(a,j+[-.084 .084],[rr(j) yy(j)],'-','LineWidth',1,'Color',c.l);end
h1=dot(a,(1:4)-.084,rr,c.b,'o',5,'w');h2=dot(a,(1:4)+.084,yy,c.o,'s',5);
set(a,'YLim',logends([rr;yy]),'YScale','log','XLim',[.5 4.5],'XTick',1:4,'XTickLabel',{'H, B','H, BT','R, B','R, BT'});
label(a,'Branch and input','Stress error (MPa)');key(a,[h1 h2],{'RMS','Maximum'})
for k=1:2
 a=frame(f,k+2);
 if k==1,m=9;else,m=17;end
 s=D(D.knots==m,:);assert(height(s)==10)
 y=zeros(5,2);n=0;
 for group=["04","other","side","normal","sector"]
  n=n+1;
  if n==1,p=num(s.group)==4;else,p=s.group==group;end
  y(n,:)=[s.maxDiffMPa(p&s.arm=="H"),s.maxDiffMPa(p&s.arm=="R")];
 end
 for j=1:5,plot(a,j+[-.094 .094],y(j,:),'-','LineWidth',1,'Color',c.l);end
 h1=dot(a,(1:5)-.094,y(:,1),c.b,'o',5.1,'w');h2=dot(a,(1:5)+.094,y(:,2),c.o,'s',5.1);
 assert(min(y(:))>5.e-5 && max(y(:))<1.e-2)
 set(a,'YLim',[5.e-5 1.e-2],'YScale','log','XLim',[.5 5.5],'XTick',1:5,'XTickLabel',{'04','Other','Side','Normal','Sector'});
 label(a,'Population',sprintf('%d vs 81 knots (MPa)',m));key(a,[h1 h2],{'Held','Retightened'})
end
ship(f,folder,'S19')
end

function severe(get,folder,c,D,labels)
Z=get('engineering/leverage');
Q=get('engineering/leverage_window');
H=get('engineering/hull');
R=get('engineering/record_selection');
C=get('challenge/projection_errors');
T=get('challenge/uniform_limits');
f=sheet;a=frame(f,1);
rows=R.selected==1;
for i=1:7
 x=Z.dlc==D.dlc(i);
 y=sort(Z.maximum(x));
 h1=dot(a,i+linspace(-.21,.21,numel(y)),y,c.g,'o',2.8,'w');
 m=Z.maximum(ismember(Z.member,R.member(rows))&x);
 assert(isscalar(m))
 h2=dot(a,i,m,c.b,'s',4.7);
end
[pk,t]=max(Z.maximum);id=find(D.dlc==Z.dlc(t));
h3=dot(a,id+.21,pk,c.o,'d',6);
sampleaxis(a,labels,'Peak leverage per record',logends(Z.maximum))
a.YScale='log';
key(a,[h1 h2 h3],{'Record','Medoid','Maximum'})
a=frame(f,2);
hx=[H.q;H.q(1)];hy=[H.torsion_MNm;H.torsion_MNm(1)];
use=Q.kept==1;
h1=series(a,hx,hy,c.g,'--','none',1);
h2=series(a,Q.q,Q.torsion_MNm,c.t,'-','.',1,3.4);
h3=dot(a,Q.q(use),Q.torsion_MNm(use),c.b,'o',4.2,'w');
[pk,j]=max(Q.leverage);
h4=dot(a,Q.q(j),Q.torsion_MNm(j),c.o,'d',6);
set(a,'XLim',edges([hx;Q.q],.25),'YLim',edges([hy;Q.torsion_MNm],.19))
label(a,'Bending multiplier','Torque (MN m)')
key(a,[h1 h2 h3 h4],{'Seven windows','New path','Knots','Maximum'})
a=frame(f,3);
p=C(C.model=="paired",:);b=C(C.model=="bending",:);
assert(height(p)==5&&isequal(p.group,b.group))
for j=1:5
 y=[p.representativeMPa(j) p.testMPa(j) b.testMPa(j)];
 plot(a,[j-.15 j j+.15],y,'-','Color',c.l,'LineWidth',1.1)
end
h1=dot(a,(1:5)-.15,p.representativeMPa,c.g,'d',4.8,'w');
h2=dot(a,1:5,p.testMPa,c.b,'o',5.1,'w');
h3=dot(a,(1:5)+.15,b.testMPa,c.o,'s',4.5);
set(a,'YLim',logends([p.representativeMPa;p.testMPa;b.testMPa]),'YScale','log','XLim',[.5 5.5],'XTick',1:5,'XTickLabel',{'04','Other','Side','Normal','Sector'})
label(a,'Population','Peak stress error (MPa)')
key(a,[h1 h2 h3],{'Medoid, both','New, both','New, bending'})
a=frame(f,4);
t=T(T.view=="sector"&T.n==44524,:);
x=t(t.model=="bending",:);y=t(t.model=="paired",:);
assert(isequal(x.member,y.member)&&height(x)==342)
for i=1:7
 u=sort(x.ratio(x.dlc==D.dlc(i)));v=sort(y.ratio(y.dlc==D.dlc(i)));
 h1=dot(a,i+linspace(-.215,-.045,numel(u)),u,c.o,'s',2.8,'w');
 h2=dot(a,i+linspace(.045,.215,numel(v)),v,c.b,'o',2.9,'w');
end
h3=ref(a,1);
sampleaxis(a,labels,'Damage bound / reserve',logends([t.ratio;1]));a.YScale='log';
key(a,[h1 h2 h3],{'Bending','Both moments','Limit'})
ship(f,folder,'S21')
end

function selectiontest(get,folder,c)
D=get('selection/exclusion_cases');
V=get('selection/exclusion_vertices');
B=get('selection/exclusion_peaks');
T=get('selection/existence_cases');
X=get('selection/existence_witnesses');
R=get('selection/reciprocal_limits');
pick=@(a,b,d) d.old==a & d.future==b & d.bolt=="W3" & d.weld=="DNV_normal";
f=sheet;a=frame(f,1);
z=V(pick("W225","U",V),:);j=X(pick("W225","U",X),:);
x=sort(unique([42700 43200 43600 44000 44200 44400 z.n(end)]));
p=interp1(z.n,z.cap,x);q=(1.-x*j.pLo)/j.uLo;
h1=series(a,x/1000,p/1000,c.g,'-','o',1,3.9);
h2=series(a,x/1000,q/1000,c.p,'--','s',1,3.9);
h3=dot(a,j.n/1000,j.t/1000,c.o,'d',6.);
set(a,'XLim',[42.55 44.68],'YLim',[-3 74],'XTick',42.8:.4:44.4,'YTick',0:20:60)
label(a,'Prior W225 blocks (thousands)','Future U blocks (thousands)')
key(a,[h1 h2 h3],{'Joint cap','Retained fibre','Feasible pair'})
a=frame(f,2);
z=V(pick("U","W225",V),:);
b=B(B.field=="U" & B.bolt=="W3",:);d=B(B.field=="W225"& B.bolt=="W3",:);
assert(isequal(b.section,(1:240)') && isequal(b.section,d.section))
x=sort(unique([0:1000:49000 z.n(2)]));y=interp1(z.n,z.cap,x);
q=@(ii,t) max(b.peakHi(ii)*x+d.peakHi(ii)*y/t,[],1);
v1=q(31:40,1);v2=q(201:210,1);v3=q(31:40,1.1);
u=D(pick("U","W225",D),:);
assert(abs(u.firstBound-max(v1))<1.e-6 && abs(u.secondBound-max(v2))<1.e-6 && abs(u.thresholdBound-max(v3))<1.e-6)
h1=series(a,x/1000,v1,c.p,'-','s',7,3.9);
h2=series(a,x/1000,v2,c.b,'--','o',7,4);
h3=series(a,x/1000,v3,c.t,'-.','^',7,4);
h4=ref(a,1);
set(a,'XLim',[-1.5 50.5],'YLim',[.79 1.16],'XTick',0:10:50,'YTick',.8:.1:1.1)
label(a,'Prior U blocks (thousands)','Upper bound on damage')
key(a,[h1 h2 h3 h4],{'04, any gain','21, any gain','04, 10% gain','Limit'})
a=frame(f,3);a.Position=a.Position+[.34 0 -.34 0];
A=["U","W45","U","W45","W225","W225","L0","L1"];
G=["W45","U","W225","W225","U","W45","H0","H1"];
types=["W3","F1","EC3"];
h=gobjects(4,1);
for i=1:8
 for k=1:3
  w=T(T.old==A(i)&T.future==G(i)&T.bolt==types(k),:);
  assert(height(w)==4 && size(unique(w{:,{'site','positive','aboveTen'}},'rows'),1)==1)
  if w.site(1)==0
   h(1)=dot(a,k,9-i,c.g,'x',5.5);
  elseif w.aboveTen(1)<0
   assert(w.site(1)==4);h(2)=dot(a,k,9-i,c.p,'s',5.4,'w');
  elseif w.site(1)==4
   h(3)=dot(a,k,9-i,c.p,'s',5.4);
  else
   assert(w.site(1)==3);h(4)=dot(a,k,9-i,c.b,'o',5.5);
  end
 end
end
set(a,'YTick',1:8,'YTickLabel',flip(A+" / "+G),'YLim',[.35 8.75],'XTick',1:3,'XTickLabel',types,'XLim',[.52 6.15])
xlabel(a,'Bolt resistance curve')
key(a,h,{'No gain','04, below 10%','04, over 10%','03, over 10%'})
a=frame(f,4);
weld=["DNV_normal","DNV_sector","IIW_normal","IIW_sector"];
h=gobjects(2,1);
col=[c.b;c.t];mk={'o','d'};
for i=1:2
 for k=1:4
  mask=@(t) t.old==A(i) & t.future=="W225" & t.weld==weld(k) & t.bolt=="W3";
  j=R(mask(R),:);b=X(mask(X),:);
  assert(height(j)==1 && height(b)==1)
  at=k+.22*(i-1.5);q=100*([b.ratioLo,j.upper]-1.);
  h(i)=plot(a,[at at],q,'Color',col(i,:),'LineWidth',1.2,'Marker',mk{i},'MarkerSize',4.8,'MarkerFaceColor','w');
  dot(a,at,q(2),col(i,:),mk{i},4.8);
 end
end
set(a,'XLim',[.48 4.55],'YLim',[-.08 4.62],'XTick',1:4,'XTickLabel',{'DNV N','DNV S','IIW N','IIW S'},'YTick',0:4)
label(a,'Weld assessment','Bound on peak gain (%)')
key(a,h,{'U first','W45 first'})
ship(f,folder,'S22')
end
function intervalclassification(get,folder,c)
F=get('angles/angular_factors');D=get('angles/continuum_points');
assert(height(F)==10 && height(D)==5)
f=sheet;
for j=1:2
 a=frame(f,j);q=F(F.old=="L"+string(j-1) & F.shiftStep==2.5,:);
 u=q(q.clock>1,:);v=q(q.clock<1,:);
 assert(height(u)==2 && all(u.material==[2.5;.025]) && all(v.material==u.material))
 h0=ref(a,1.10);
 h1=series(a,1:2,u.lower,c.o,'--','d',1,3.8);
 h2=series(a,1:2,v.lower,c.b,'-','o',1,3.6);
 set(a,'XLim',[.71 2.29],'XTick',[1 2],'XTickLabel',{'2.5','0.025'})
 if j==1
  set(a,'YLim',[1.088 1.1158],'YTick',1.090:.005:1.115);ytickformat(a,'%.3f')
 else
  set(a,'YLim',[1.074 1.156],'YTick',1.08:.02:1.14);ytickformat(a,'%.2f')
 end
 label(a,'Fibre spacing (°)','Guaranteed horizon ratio')
 key(a,[h1 h2 h0],{'Prior grid 2.5°','Prior grid 0.025°','Threshold'})
end
for j=3:4
 a=frame(f,j);
 if j==3
  q=D(1:2,:);tick={'L0 to H0','L1 to H1'};
  set(a,'YLim',[1.085 1.136],'YTick',1.09:.01:1.13);ytickformat(a,'%.2f')
  label(a,'Preload change','Guaranteed horizon ratio')
 else
  q=D(3:5,:);tick={'Aligned','Lower','Upper'};
  set(a,'YLim',[1.092 1.1068],'YTick',1.092:.004:1.108)
  ytickformat(a,'%.3f');label(a,'Registration within ±5°','Horizon ratio')
 end
 x=(1:height(q))';
 h0=ref(a,1.10);
 h1=dot(a,x-.18,q.coarse,c.o,'d',5,'w');
 h2=dot(a,x,q.fine,c.b,'o',4.5);
 for k=1:height(q)
    ix=x(k)+.18;
    h3=plot(a,[ix ix],[q.lo(k) q.hi(k)],'LineWidth',2.6,'Color',c.t);
    for u=[q.lo(k) q.hi(k)],plot(a,ix+[-.065 .065],[u u],'LineWidth',1.1,'Color',c.t);end
 end
 set(a,'XLim',[.49 height(q)+.51],'XTick',x,'XTickLabel',tick)
 key(a,[h1 h2 h3 h0],{'2.5° grid','0.025° grid','Continuous','Threshold'})
end
ship(f,folder,'S23')
end

function Y=windowset(X,n,v)
Y=X(X.n==n & X.view==v & X.count=="window" & ismember(X.run,"D"+string(1:7)),:);
assert(isequal(Y.run(:),"D"+string((1:7)')))
end
function mixtures(get,folder,c)
D=get('engineering/span_summary');labels=loadnames(D.dlc);
T=get('engineering/spectrum_limits');T=T(T.view=="sector"&T.model=="paired",:);
f=sheet(6);
a=frame(f,1);
for i=1:7
 vals=T(T.dlc==D.dlc(i),:);
 v=sort(vals.observed(vals.n==44522));w=sort(vals.observed(vals.n==44524));
 h1=dot(a,i-.125+linspace(-.10,.10,numel(v)),v,c.b,'o',2.8,'w');
 h2=dot(a,i+.125+linspace(-.10,.10,numel(w)),w,c.o,'s',2.6);
end
h3=ref(a,1);
sampleaxis(a,labels,'Bound / reserve under holding',logends([T.observed;1]))
a.YScale='log';a.YMinorTick='off';a.YTick=10.^(-10:2:0);key(a,[h1 h2 h3],{'44,522','44,524','Limit'})

a=frame(f,2);
P=get('engineering/mixture_points');
P=P(P.suite=="seven"&P.scope=="window"&P.arms=="H",:);
U=P(P.group=="M04",:);V=P(P.group=="main",:);assert(height(U)==7 &&isequal(U.run,V.run))
assert(all(U.site==V.site)&all(U.site==U.site(1)))
h1=sevenpoints(a,V.fraction*100,c.k,'^',-.08);
h2=sevenpoints(a,U.fraction*100,c.p,'o',.08);
sampleaxis(a,labels,'Bolt / weld damage bound (%)',[.0048 18])
set(a,'YScale','log','YTick',[.01 .1 1 10],'YTickLabel',{'0.01','0.1','1','10'},'YMinorTick','off')
key(a,[h1 h2],{'Any main bolt','Bolt 04'})
a=frame(f,3);
X=get('engineering/continuation_large');
h0=ref(a,1.1);
vs=["normal","sector"];cm=[c.b;c.o];mk={'o','s'};
for j=1:2
 L=zeros(4,2);
 for r=1:2
    Y=windowset(X,44519+r,vs(j));
    L(r:2:4,:)=[min(Y.CHlo(2:3),Y.CRlo(2:3)) min(Y.CHhi(2:3),Y.CRhi(2:3))];
 end
 for k=1:4
  x=k+(j-1.5)*.245;
  plot(a,[x x],L(k,:),'-','LineWidth',1.4,'Color',cm(j,:))
  for t=1:2,plot(a,x+[-.06 .06],L(k,t)*[1 1],'-','LineWidth',1.1,'Color',cm(j,:));end
  hs(j)=dot(a,x,mean(L(k,:)),cm(j,:),mk{j},4.1,'w');
 end
end
set(a,'XLim',[.47 4.53],'XTick',1:4,'XTickLabel',{'2.4a / 0','2.4a / 1','2.4b / 0','2.4b / 1'},'YLim',[.79 6.18],'YTick',[1 1.5 2 3 5],'YTickLabel',{'1','1.5','2','3','5'},'YScale','log','YMinorTick','off')
label(a,'DLC / prior blocks above 44,520','Cleared / better reference')
key(a,[hs(1) hs(2) h0],{'Normal','Sector','10% gain'})
a=frame(f,4);
j=[1 4 5 6 7];z=windowset(get('engineering/continuation'),44521,"normal");q=windowset(get('engineering/continuation_small'),44521,"normal");
y=1.e6*([q.CHlo(j) q.CHhi(j)]-1);s=1.e6*([z.CHlo(j) z.CHhi(j)]-1);
h0=ref(a,0);
for i=1:5
 x=i+.084;h1=plot(a,[x x],y(i,:),'-','Color',c.l,'LineWidth',3.1);
 h2=plot(a,[i i]-.084,s(i,:),'-','Color',c.k,'LineWidth',1.5);
end
h2=dot(a,(1:5)-.084,mean(s,2),c.k,'d',4.5,'w');
set(a,'XLim',[.5 5.5],'XTick',1:5,'XTickLabel',labels(j),'YLim',[-12,265],'YTick',0:50:200)
label(a,'Design load case','Gain over holding (ppm)')
key(a,[h2 h1 h0],{'Prior rounding','With ±25 Pa','Zero'})
a=frame(f,5);
G=get('engineering/continuation_groups_large');
G=G(G.arm=="H"&G.n==0&G.count=="window"&ismember(G.run,"D"+string(1:7)),:);
side=G(G.group=="side",:);
h0=ref(a,1);
for j=1:2
   v=G(G.group==vs(j),:);
   assert(isequal(side.run,v.run)&&isequal(v.run,"D"+string((1:7)')))
   L=[v.lo./side.hi v.hi./side.lo];
   for k=1:7
      x=k+(j-1.5)*.245;
      plot(a,[x x],L(k,:),'-','LineWidth',1.35,'Color',cm(j,:))
      for t=1:2,plot(a,x+[-.055 .055],L(k,t)*[1 1],'-','LineWidth',1.0,'Color',cm(j,:));end
      hs(j)=dot(a,x,mean(L(k,:)),cm(j,:),mk{j},4.2,'w');
   end
end
sampleaxis(a,labels,'Weld / side bolt life',[.48 1.81])
a.YTick=.6:.2:1.8;
key(a,[hs(1) hs(2) h0],{'Normal','Sector','Parity'})
a=frame(f,6);
tags=["D2","coupledD2","slipD2","D2p3"];
picks=["window","cyclic"];cm=[c.b;c.t];
h0=ref(a,.07);
for j=1:2
   v=X(X.n==0&X.view=="sector"&X.count==picks(j),:);
   [hit,ind]=ismember(tags,v.run);
   assert(all(hit));v=v(ind,:);
   assert(all(v.RPoints=="TC1-18/0"&v.HPoints=="TC1-18/0"))
   L=100*[1-v.RHhi 1-v.RHlo];
   for k=1:4
      x=k+(j-1.5)*.25;
      plot(a,[x x],L(k,:),'-','LineWidth',1.3,'Color',cm(j,:))
      for t=1:2,plot(a,x+[-.065 .065],L(k,t)*[1 1],'-','LineWidth',1.0,'Color',cm(j,:));end
      hs(j)=dot(a,x,mean(L(k,:)),cm(j,:),mk{j},4.2,'w');
   end
end
set(a,'XLim',[.45 4.55],'XTick',1:4,'XTickLabel',{'Base','Mesh','Slip','3 passes'},'YLim',[0 .345],'YTick',0:.05:.30)
label(a,'DLC 2.4a stress history','Loss relative to holding (%)')
key(a,[hs(1) hs(2) h0],{'Separate','Closed','Zero initial charge'})
ship(f,folder,'S24')
end

function loadreturns(get,folder,c)
f=sheet(6);
a=frame(f,1);
P=get('engineering/window_samples');
P=P(P.dlc=="dlc2.4a"&P.use17==1,:);
x=P.My_kNm/1000;y=P.Mz_kNm/1000;
assert(numel(x)==17)
h0=series(a,x,y,c.b,'-','o',1,3.7);
h1=plot(a,x([end 1]),y([end 1]),'--','Color',c.o,'LineWidth',1.25);
h2=dot(a,x(1),y(1),c.t,'s',5);
h3=dot(a,x(end),y(end),c.k,'d',5);
set(a,'XLim',[-80 100],'YLim',[-1.64 3.42],'XTick',-80:40:80,'YTick',-1:3)
label(a,'Bending moment (MN m)','Torque (MN m)')
key(a,[h0 h1 h2 h3],{'17 knots','Return','Start','End'})
a=frame(f,2);
E=get('engineering/return_errors');
pops=["M04","all_main","side","DNV"];y=zeros(4,4);
mx={'o','s','o','s'};co=[c.b;c.o;c.b;c.o];
for i=1:4
 v=E(E.part==pops(i),:);
 for j=1:4
   arms=["H" "R" "H" "R"];pick=["one" "one" "two" "two"];
   y(i,j)=v.peak(v.comparison==pick(j)&v.arm==arms(j));
 end
end
for j=1:4
 face='w';if j>2,face=co(j,:);end
 hs(j)=dot(a,(1:4)+.178*(j-2.5),y(:,j),co(j,:),mx{j},4.4,face);
end
set(a,'XLim',[.52 4.48],'XTick',1:4,'XTickLabel',{'Bolt 04','All main','Side','Welds'})
if min(y(:))>0 && max(y(:))/min(y(:))>24
 a.YScale='log';a.YLim=logends(y);a.YMinorTick='off';
else
 a.YLim=edges(y,.54,true);
end
label(a,'Population','Peak stress difference (MPa)')
set(a,'YTick',10.^(-5:0),'YLim',[1e-5 3])
key(a,hs,{'H12','R12','H23','R23'})
X=get('engineering/continuation');
masks=["D2","coupledD2","slipD2","D2p1","D2p2","D2p3"];
for ip=3:4
 a=frame(f,ip);both=[];col=[c.b;c.o];if ip==4,col(2,:)=c.t;end
 for j=1:2
    if ip==3
       rows=X(X.n==44519+j&X.count=="window"&X.view=="normal",:);lab={'44,520','44,521'};
       lim=[rows.RHlo rows.RHhi];title='Retightened / held horizon';
    else
       v=["normal","sector"];
       rows=X(X.n==44521&X.count=="window"&X.view==v(j),:);lab={'Normal','Sector'};
       lim=[rows.CHlo rows.CHhi];title='Cleared / held horizon';
    end
    [hit,ind]=ismember(masks,rows.run);assert(all(hit))
    lim=lim(ind,:);both=[both;lim];
    for i=1:numel(masks)
       x=i+.24*(j-1.5);
       plot(a,[x x],lim(i,:),'-','Color',col(j,:),'LineWidth',1.1)
       for q=1:2
           plot(a,x+[-.055 .055],lim(i,q)*[1 1],'-','Color',col(j,:),'LineWidth',1.0)
       end
       hs(j)=dot(a,x,mean(lim(i,:)),col(j,:),mx{j},4.2,'w');
    end
 end
 set(a,'XLim',[.48 6.52],'XTick',1:6,'XTickLabel',{'Base','Mesh','Slip','1 / 2','1 / 3','3 / 3'},'YLim',edges(both,.52,false))
 label(a,'Stress history',title);key(a,hs(1:2),lab)
end
M=get('engineering/matched_horizons');
D=get('engineering/continuation_large');
D=D(D.run=="D2"&D.n==44521&D.count=="window",:);
F=get('engineering/continuation');F=F(F.run=="D2"&F.n==44521&F.count=="window",:);
M=M(M.count=="window",:);
v=["normal","sector"];clr=[c.b;c.t];keyname=["RH","CH"];
for l=1:2
 a=frame(f,4+l);lim=keyname(l);
 for j=1:2
   base=D(D.view==v(j),:);orig=F(F.view==v(j),:);
   tm=M(M.view==v(j),:);L=[];Y=[];
   for q=1:2
     unit=tm(tm.errorMPa==(q-1)*.01,:);
     idx=[find(unit.n==44521&unit.scale=="absolute");find(unit.n==44521&unit.scale=="fraction")];
     ids=find(unit.scale=="integer");[~,seq]=sort(unit.n(ids));ids=ids(seq);
     assert(isequal(unit.n(ids)',44557:44560))
     w=unit([idx;ids],:);if q==1,fr=orig;else,fr=base;end
     z=[[fr.(lim+"lo"); w.(lim+"lo")] [fr.(lim+"hi");w.(lim+"hi")]];
     if q==1,Y=mean(z,2);else,L=z;end
   end
   assert(all(L(:,1)<=Y&Y<=L(:,2)))
   xx=(1:7)+.205*(j-1.5);
   for k=1:7
    plot(a,[xx(k) xx(k)],L(k,:),'-','Linewidth',1.05,'Color',clr(j,:))
    for t=1:2
      plot(a,xx(k)+[-.061 .061],L(k,t)*[1 1],'-','Color',clr(j,:),'LineWidth',1)
    end
   end
   hs(j)=dot(a,xx,Y,clr(j,:),mx{j},4.1,'w');
 end
 h0=ref(a,1);
 set(a,'XLim',[.42 7.56],'XTick',1:7,'XTickLabel',{'Ref','Count','Share','57','58','59','60'},'XTickLabelRotation',0)
 if l==1
    set(a,'YLim',[-.07 1.36],'YTick',0:.3:1.21)
    label(a,'Basis or blocks after 44,500','Retightened / held horizon')
 else
    set(a,'YLim',[.18 8.35],'YTick',1:2:7)
    label(a,'Basis or blocks after 44,500','Cleared / held horizon')
 end
 key(a,[hs(1:2) h0],{'Normal','Sector','Equal life'})
end
ship(f,folder,'S25')
end

function compliance(get,folder,c)
f=sheet;
P=get('mechanics/conditions');names=["full","coupled","slip"];marks={'Reference','Mesh','Slip'};
z=P(P.arm=="H"&P.point=="S59/590",:);
[ok,idx]=ismember(names,z.run);assert(all(ok));z=z(idx,:);
assert(all(abs(z.rangeMPa-z.axial-z.bending)<1e-11))
a=frame(f,1);
colour=[c.b;c.p];
for i=1:3
 yy=[0 z.axial(i) z.rangeMPa(i)];
 for j=1:2
   hs(j)=patch(a,i+[-.217 .217 .217 -.217],yy(j+[0 0 1 1]),colour(j,:),'EdgeColor','w','LineWidth',.65);
 end
end
set(a,'XTick',1:3,'XTickLabel',marks,'XLim',[.42 3.58],'YLim',[0 7],'YTick',0:2:6)
label(a,'Model','Stress range (MPa)')
key(a,hs,{'Axial','Bending'})
a=frame(f,2);
Y=zeros(3,2);
for i=1:3
 rows=get(['bounds/' char(names(i)) '_populations']);
 sel=rows(rows.n==44000 & rows.key=="H" & rows.mode=="fixed",:);
 [ok,idx]=ismember(["side","normal"],string(sel.group));assert(all(ok));sel=sel(idx,:);
 assert(sel.sample(1)=="S59/590"&&sel.sample(2)=="DB3-04/2")
 Y(i,:)=.5*(sel.low+sel.high)'/1e9;
 x=[i-.102 i+.102];plot(a,x,Y(i,:),'-','LineWidth',1.1,'Color',c.l)
end
h0=dot(a,(1:3)-.102,Y(:,1),c.p,'s',5.4,'w');h1=dot(a,(1:3)+.102,Y(:,2),c.t,'o',5.4);
set(a,'XTick',1:3,'XTickLabel',marks,'XLim',[.42 3.58],'YLim',[0 70],'YTick',0:15:60)
label(a,'Model','Held horizon (billion probes)')
key(a,[h0 h1],{'Side bolt 59','Weld DB3-04'})
a=frame(f,3);
A=get('bounds/common_limits');A=A(A.view=="normal"&A.mode=="quantized",:);
[ok,idx]=ismember(names,A.run);assert(all(ok));A=A(idx,:);
colour=[c.b;c.o];mk={'o','s'};
for j=1:2
 if j==1,xx=[A.controlLo A.controlHi];else,xx=[A.endLo A.endHi];end
 xx=xx-44521;
 for i=1:3
    y=i+.18*(j-1.5);
    plot(a,xx(i,:),[y y],'-','Color',colour(j,:),'LineWidth',1.25)
    for k=1:2
       plot(a,[xx(i,k) xx(i,k)],y+[-.062 .062],'-','Color',colour(j,:),'LineWidth',.9)
    end
    hs(j)=dot(a,mean(xx(i,:)),y,colour(j,:),mk{j},3.1,'w');
 end
end
h0=xline(a,1,':','Color',c.g,'Linewidth',1.0);h0.Alpha=1;
set(a,'YTick',1:3,'YTickLabel',marks,'YDir','reverse','YLim',[.5 4.52],'XLim',[.47 1.53],'XTick',.5:.25:1.5,'YGrid','off','XGrid','on')
label(a,'Blocks after 44,521','')
key(a,[hs h0],{'Held switch','Retightened limit','44,522'})
a=frame(f,4);
W=get('actions/slip_boundaries');W=W(W.curve=="W3"&W.view=="normal"&W.local==.0001&W.rule=="finite",:);
Q=get('actions/slip_actions');Q=sortrows(Q(Q.curve=="W3"&Q.view=="normal"&Q.local==.0001&Q.rule=="finite"&ismember(Q.n,44521:44522),:),'n');
assert(height(Q)==2&&height(W)==1&&all(Q.V_point=="DB3-04/2/0.0")&&all(Q.C_point==Q.V_point)&&Q.H_point(2)=="M04/40/-141.4153")
left=num(W.H_to04)-44521;right=W.R_end-44521;
x=[linspace(0,left,50) linspace(left,right,80)];
h=interp1([0,1],Q.V,x);
k=x>=left;
h(k)=interp1([left 1],[interp1([0 1],Q.V,left) Q.H(2)],x(k));
y=100*(interp1([0 1],Q.C,x)./h-1);
assert(abs(y(end)-W.maxNet_ppm*1e-4)<1e-7&&right<1&&right>left)
h0=ref(a,10);
h1=plot(a,x,y,'-','Linewidth',1.55,'Color',c.t);
h2=dot(a,left,y(find(k,1)),c.b,'o',5.4);
h3=dot(a,right,y(end),c.o,'s',5.3,'w');
set(a,'XTick',0:.2:1.0,'XLim',[-.028 1.019],'YLim',[-1.12 11.2],'YTick',0:2:10)
label(a,'Blocks after 44,521','Gain over both actions (%)')
key(a,[h1 h2 h3 h0],{'Slip','Held switch','Open limit','10% gain'})
ship(f,folder,'S26')
end
