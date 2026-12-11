function plot_probe(selected)
if nargin<1, selected=["Figure_S2","Figure_S3","Figure_S4"]; end
selected=string(selected); assert(all(ismember(selected,["Figure_S2","Figure_S3","Figure_S4"])));
base=fileparts(mfilename('fullpath')); folder=fullfile(fileparts(base),'figures');
if ~isfolder(folder), mkdir(folder); end
T=@(f) readtable(fullfile(base,[f '.csv']),'TextType','string','VariableNamingRule','preserve');
A=T('probe_summary'); L=T('probe_trace'); C=T('convergence'); V=T('benchmark_comparison');
P=T('pressure_return_check'); R=T('shear_return_check'); B=T('sensitivity'); D=T('mismatch');
spec=jsondecode(fileread(fullfile(base,'protocol.json')));
assert(height(A)==24 && height(C)==72 && height(D)==24 && height(V)==32);
cl=[89 102 117;120 81 169;170 106 0;0 109 127;159 55 90]/255;
style={'-','--',':','-.'};mk={'o','s','^','d'};names=["H","Rplus","I"]; lab={'H','R+','I'};
f=newfig; h=cell(4,1);
ax=panel(f,1); hold(ax,'on');
for j=1:2
    h{j}=curve(ax,0:3,spec.histories(j,:),cl(j,:),style{j},mk{j});
    h{j+2}=curve(ax,3:6,spec.probes(j,:),cl(j+2,:),style{j+2},mk{j+2});
end
xline(ax,3,'-','Color',[.7 .7 .7],'HandleVisibility','off','LineWidth',.8);
scale(ax,[-.12 6.12],[-5.7 5.7],0:6,-5:2.5:5,'Path vertex','Load multiplier, {\itq}');
key(ax,[h{:}],{'AB','BA','0.5','3'},4);
for i=1:2
    ax=panel(f,i+1);hold(ax,'on'); amps=[.5 3]; u=amps(i);
    for j=1:3
        z=L(L.arm==names(j) & L.amplitude==u & L.cycle==1,:);
        pos=z.leg-1;
        take=z.leg==1; pos(take)=z.q(take)/u;
        take=z.leg==2; pos(take)=1+(u-z.q(take))/(2*u);
        take=z.leg==3; pos(take)=2+(z.q(take)+u)/u;
        h{j}=curve(ax,[0;pos],[0;z.increment_rms_MPa*1000],cl(j,:),style{j},mk{j});
        ind=unique([1:ceil(height(z)/5):height(z)+1,height(z)+1]); set(h{j},'MarkerIndices',ind);
    end
    scale(ax,[-.035 3.035],[-.14 3.6],0:3,0:1:3,'Probe multiplier, {\itq}','Increment contrast (kPa)');
    xticklabels(ax,{'0',sprintf('+%g',u),sprintf('−%g',u),'0'});key(ax,[h{1:3}],lab,3);
end
ax=panel(f,4); hold(ax,'on'); ds=zeros(3,3);
for j=1:3
    v=A(A.arm==names(j) & A.amplitude==.5,:);
    ds(j,:)=[v.peak_increment_rms_MPa(1),v.peak_increment_rms_MPa(2),v.start_gap_rms_MPa(2)]*1000;
end
gbar=bar(ax,1:3,ds',.82,'grouped'); drawnow;
for j=1:3
    set(gbar(j),'FaceColor',cl(j,:),'EdgeColor','none');
    isnull=ds(j,:)<1e-8;
    plot(ax,gbar(j).XEndPoints(isnull),ds(j,isnull),'LineStyle','none','Marker',mk{j},'MarkerSize',4.2,'Color',cl(j,:),'MarkerFaceColor','w','LineWidth',1.2,'HandleVisibility','off');
end
scale(ax,[.45 3.55],[-.15 3.6],1:3,0:1:3,'Small probe','Shear contrast (kPa)');
xticklabels(ax,{'Peak 1','Peak 2','Start 2'});key(ax,gbar,lab,3);
deliver(f,folder,'Figure_S2',selected);
f=newfig;ax=panel(f,1);hold(ax,'on');
for j=1:2
    choices=["Rplus_AB","Rplus_BA"]; z=V(V.case==choices(j),:);
    h{j}=plot(ax,0:7,z.reference_MPa,'Color',cl(j,:),'LineWidth',1.5,'LineStyle',style{j});
    h{j+2}=plot(ax,0:7,z.solver_MPa,'LineStyle','none','Marker',mk{j},'Color',cl(j,:),'MarkerSize',5.2,'LineWidth',1);
end
scale(ax,[-.18 7.18],[-.15 .24],0:7,-.1:.1:.2,'Verification step','Bar stress (MPa)');
key(ax,[h{1:2} h{3:4}],{'AB','BA','FE AB','FE BA'},4);
ax=panel(f,2);hold(ax,'on');
for j=1:2
    choices=["H","U"]; z=P(P.layout==choices(j),:);
    h{j}=curve(ax,z.q,z.envelope_rms_error_MPa,cl(2*j-1,:),style{j},mk{j});
end
scale(ax,[-5.25 5.25],[-.005 .13],-5:2.5:5,0:.04:.12,'Return multiplier, {\itq}','Pressure RMS error (MPa)');
key(ax,[h{1:2}],{'Weak sector','Uniform'},2);
ax=panel(f,3);hold(ax,'on');
mnames=["secant","scalar_cap","vector_cap"];
for j=1:3
    z=R(R.method==mnames(j),:);
    h{j}=curve(ax,z.q,z.projected_field_rms_error_MPa,cl(j,:),style{j},mk{j});
    if j==3, set(h{j},'MarkerSize',3.7,'MarkerFaceColor',cl(j,:),'LineStyle','none'); end
end
scale(ax,[-5.25 5.25],[.18 .71],-5:2.5:5,.2:.1:.7,'Return multiplier, {\itq}','Shear RMS error (MPa)');
key(ax,[h{1:3}],{'Elastic','Scalar','Vector'},3);
ax=panel(f,4);hold(ax,'on');n=[2,4,8];e=zeros(1,3);
for j=1:3,e(j)=max(C.max_common_knot_error_all_MPa(C.subdivision==n(j)));end
curve(ax,1:3,e*1e14,cl(2,:),'-','o');scale(ax,[.7 3.3],[0 5.6],1:3,0:1:5,'Subdivisions per interval','Stress error (10^{-14} MPa)');
xticklabels(ax,{'2','4','8'});deliver(f,folder,'Figure_S3',selected);
f=newfig;
for i=1:3
    ax=panel(f,i);hold(ax,'on');
    if i==1, opts=[.5,1,2];xl='Shear drive factor';yl=[0,11.6];yt=0:2:10;
    elseif i==2,opts=[.2,.3,.4];xl='Friction coefficient, \mu';yl=[0 4.6];yt=0:1:4;
    else,opts=[1,2,4];xl='Pressure knot stride';yl=[2.4 3.35];yt=2.4:.2:3.2;end
    for j=1:3
        vals=zeros(1,3);
        for k=1:3
            gain=1; mu=.3; stride=1;
            if i==1,gain=opts(k);elseif i==2,mu=opts(k);else,stride=opts(k);end
            z=[A;B];q=z.arm==names(j)&z.amplitude==3&z.cycle==1&z.knot_stride==stride&z.shift==0&z.gain==gain&abs(z.mu-mu)<1e-9;
            assert(nnz(q)==1);vals(k)=z.peak_increment_rms_MPa(q)*1000;
        end
        h{j}=curve(ax,opts,vals,cl(j,:),style{j},mk{j});
        if j==1,set(h{j},'MarkerSize',6.5);elseif j==2,set(h{j},'MarkerSize',4);end
    end
    pad=range(opts)*.08;scale(ax,[min(opts)-pad max(opts)+pad],yl,opts,yt,xl,'Increment contrast (kPa)');key(ax,[h{1:3}],lab,3);
end
ax=panel(f,4);hold(ax,'on');
for j=1:2
    amps=[.5,3];z=D(D.amplitude==amps(j),:);
    xs=unique(abs(z.relative_added_force_mismatch)); vals=zeros(size(xs));
    for k=1:numel(xs),vals(k)=max(z.peak_increment_rms_MPa(abs(z.relative_added_force_mismatch)==xs(k)));end
    h{j}=curve(ax,100*xs,1000*vals,cl(j,:),style{j},mk{j});
end
z=D(D.amplitude==3&D.history=="AB"&D.relative_added_force_mismatch>0,:);
h{3}=curve(ax,100*z.relative_added_force_mismatch,1000*z.upper_bound_MPa,cl(3,:),style{3},mk{3});
set(ax,'YScale','log','YMinorGrid','off');scale(ax,[.02 1.08],[.0003 30],[.1 .5 1],10.^(-3:1),'Mismatch in added force (%)','Spurious contrast (kPa)');
key(ax,[h{1:3}],{'0.5','3','Bound'},3);
deliver(f,folder,'Figure_S4',selected);
fprintf('H1 figures generated with MATLAB %s\n',version);
end
function f=newfig
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 13.65],'Color','w','Renderer','painters','PaperUnits','centimeters','PaperSize',[18 13.65],'PaperPosition',[0 0 18 13.65],'InvertHardcopy','off');
end
function a=panel(f,k)
x=[1.73,10.67,1.73,10.67]; y=[8.22,8.22,1.37,1.37];
a=axes(f,'Units','centimeters','Position',[x(k) y(k) 6.83 4.20],'FontName','Times New Roman','FontSize',9,'LineWidth',.8,'TickDir','out','Box','off','TickLength',[.017 .017],'XColor',[.13 .16 .20],'YColor',[.13 .16 .20],'YGrid','on','GridColor',[.53 .63 .69],'GridAlpha',.25,'Layer','top');
a.Toolbar.Visible='off';a.XAxis.Exponent=0;
annotation(f,'textbox','Units','centimeters','Position',[x(k)-1.6 y(k)+4.39 1.0 .65],'String',sprintf('(%c)',96+k),'FontName','Times New Roman','FontSize',11,'FontWeight','bold','EdgeColor','none','Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function h=curve(a,x,y,col,style,m)
h=plot(a,x,y,'Color',col,'LineStyle',style,'LineWidth',1.5,'Marker',m,'MarkerSize',4.3,'MarkerEdgeColor',col,'MarkerFaceColor','w');
end
function scale(a,xl,yl,xt,yt,xname,yname)
xlim(a,xl);ylim(a,yl);xticks(a,xt);yticks(a,yt);
xlabel(a,xname,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
ylabel(a,yname,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
end
function key(a,h,labels,n)
p=a.Position;
l=legend(a,h,labels,'Box','off','Orientation','horizontal','NumColumns',n,'FontSize',9,'FontName','Times New Roman','Interpreter','none','AutoUpdate','off','Units','centimeters');
l.ItemTokenSize=[15 9];drawnow; p2=l.Position;
l.Position=[p(1)+(p(3)-p2(3))/2 p(2)+p(4)+.19 p2(3) p2(4)];a.Position=p;
end
function deliver(f,folder,stem,selected)
if ~ismember(string(stem),selected), close(f); return; end
drawnow;
savefig(f,fullfile(folder,[stem '.fig']));
print(f,fullfile(folder,[stem '.pdf']),'-dpdf','-painters');
print(f,fullfile(folder,[stem '.png']),'-dpng','-r300');
close(f)
end

