function plot_restoration
o=fileparts(mfilename('fullpath'));p=fullfile(o,'kk_pair');folder=fullfile(fileparts(o),'Outputs');
get=@(n)readtable(fullfile(p,[n '.csv']),'TextType','string','VariableNamingRule','preserve');
B=get('Rplus_forces');C=get('Rplus_contact_probe');D=get('Rplus_details');G=get('Rplus_field');S=get('Rplus_stress');
assert(height(B)==96 && height(D)==144 && height(G)==5358 && height(C)==9);
M=sortrows(B(startsWith(B.bolt_id,"main"),:),'angle_deg');
[found,ord]=ismember(M.bolt_id,D.id);assert(all(found));T=D(ord,:);
grey=[89 102 117]/255;purple=[120 81 169]/255;amber=[170 106 0]/255;
col=[0 114 178;213 94 0;0 134 107]/255;
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 20.4],'Color','w','Renderer','painters','PaperUnits','centimeters','PaperSize',[18 20.4],'PaperPosition',[0 0 18 20.4],'InvertHardcopy','off');
a=pn(f,1);xx=M.angle_deg;
h1=cur(a,xx,M.H_before_N/1e3,grey,'-','o');
h2=cur(a,xx,M.lock_N/1e3,purple,'--','s');
h3=plot(a,xx,M.target_or_U_reference_N/1e3,':','Color',amber,'LineWidth',1.5);
angles(a);ylim(a,[220 710]);yticks(a,250:100:650);
xy(a,'Main bolt azimuth (deg)','Axial force (kN)');lg(a,[h1 h2 h3],{'H','R+','Uniform'});
a=pn(f,2);v=G.actual_change_MPa;
set(a,'YGrid','off');scatter(a,G.x,G.y,4.3,v,'filled');
axis(a,'equal');xlim(a,[-770 770]);ylim(a,[-770 770]);xticks(a,[-700 0 700]);yticks(a,[-700 0 700]);
xy(a,'{\itx} (mm)','{\ity} (mm)');
lo=min(0,min(v));hi=max(0,max(v));assert(hi>lo);
if lo<0 && hi>0
    cm=interp1([lo 0 hi],[[0 .38 .63];[.82 .85 .88];[.77 .24 .00]],linspace(lo,hi,160));
elseif hi>0
    cm=interp1([0 hi],[[.82 .85 .88];[.77 .24 .00]],linspace(0,hi,160));
else
    cm=interp1([lo 0],[[0 .38 .63];[.82 .85 .88]],linspace(lo,0,160));
end
clim(a,[lo hi]);colormap(a,cm);
a.Units='centimeters';a.Position=[10.32 15.02 4.75 4.2];
h1_vector_scale(f,[15.24 15.02 .22 4.2],[lo hi],cm,'linear','Pressure change (MPa)');
a=pn(f,3);u=zeros(24,2);
for k=1:24
    take=G.nearest_main==M.bolt_id(k);
    u(k,:)=sum([G.actual_change_MPa(take) G.additive_model_MPa(take)].*G.tributary_area_mm2(take),1)/1000;
end
h1=cur(a,xx,u(:,1),purple,'-','s');h2=cur(a,xx,u(:,2),grey,'--','o');
angles(a);xy(a,'Sector azimuth (deg)','Normal force change (kN)');lg(a,[h1 h2],{'Full model','Local addition'});
a=pn(f,4);
h1=cur(a,xx,T.H_peak_range_MPa,grey,'-','o');h2=cur(a,xx,T.R_peak_range_MPa,purple,'--','s');
angles(a);xy(a,'Main bolt azimuth (deg)','Peak stress range (MPa)');lg(a,[h1 h2],{'H','R+'});
a=pn(f,5);groups=["selected","main","side","weld"];y=zeros(4,2);
colors=[purple;col];marks={'d','o','s','^'};
for j=1:4
    z=S(S.group==groups(j),:);
    value=-100*(z.R_peak_range_MPa-z.H_peak_range_MPa)/z.H_peak_range_MPa;
    assert(value>0,'Signed rises require a different axis');
    y(j,:)=[z.max_operational_range_MPa z.R_peak_range_MPa];
    plot(a,j,value,marks{j},'LineWidth',1.5,'MarkerSize',7.5,'MarkerFaceColor',colors(j,:),'Color',colors(j,:));
end
set(a,'YScale','log','YMinorGrid','off','XTick',1:4,'XTickLabel',{'Six targets','All main','Side','Weld'});
xlim(a,[.52 4.48]);ylim(a,[1e-4 14]);yticks(a,10.^(-4:1));
xy(a,'Detail group','Reduction in peak range (%)');
a=pn(f,6);yy=y(2:4,1)./y(2:4,2);
yline(a,1,'--','Color',grey,'LineWidth',1.1,'HandleVisibility','off');
for j=1:3
    plot(a,[j j],[1 yy(j)],'-','LineWidth',1.5,'Color',col(j,:));
    plot(a,j,yy(j),marks{j+1},'LineWidth',1.5,'MarkerSize',7.5,'MarkerFaceColor',col(j,:),'Color',col(j,:));
end
set(a,'YScale','log','YMinorGrid','off','XTick',1:3,'XTickLabel',{'Main','Side','Weld'});xlim(a,[.43 3.57]);ylim(a,[1e-3 1e3]);yticks(a,10.^(-3:3));
xy(a,'Detail group','Adjustment to probe range ratio');
drawnow;
savefig(f,fullfile(folder,'Fig11.fig'));print(f,fullfile(folder,'Fig11.pdf'),'-dpdf','-painters');
print(f,fullfile(folder,'Fig11.png'),'-dpng','-r300');close(f);
fprintf('Fig11 generated in MATLAB %s\n',version);
end
function angles(a)
xlim(a,[0 360]);xticks(a,[0 90 180 270 360]);
end
function a=pn(f,k)
x=[1.76 10.7];y=[15.02 8.20 1.37];u=x(1+mod(k-1,2));v=y(ceil(k/2));
a=axes(f,'Units','centimeters','Position',[u v 6.79 4.20],'FontName','Times New Roman','FontSize',9,'LineWidth',.8,'TickDir','out','Box','off','TickLength',[.017 .017],'XColor',[.13 .16 .2],'YColor',[.13 .16 .2],'YGrid','on','GridColor',[.53 .63 .69],'GridAlpha',.25,'Layer','top');
a.Toolbar.Visible='off';hold(a,'on');
annotation(f,'textbox','Units','centimeters','Position',[u-1.64 v+4.39 1.0 .65],'String',sprintf('(%c)',96+k),'FontName','Times New Roman','FontSize',11,'FontWeight','bold','EdgeColor','none','Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function h=cur(ax,x,y,col,s,m)
h=plot(ax,x,y,'LineStyle',s,'LineWidth',1.5,'Color',col,'Marker',m,'MarkerSize',3.7,'MarkerFaceColor','w','MarkerEdgeColor',col);
end
function xy(ax,x,y)
xlabel(ax,x,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
ylabel(ax,y,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
end
function lg(ax,h,keys)
p=ax.Position;l=legend(ax,h,keys,'Box','off','Orientation','horizontal','NumColumns',numel(keys),'FontSize',9,'FontName','Times New Roman','Interpreter','none','AutoUpdate','off','Units','centimeters');l.ItemTokenSize=[15 9];drawnow;q=l.Position;
l.Position=[p(1)+(p(3)-q(3))/2 p(2)+p(4)+.19 q(3) q(4)];ax.Position=p;
end
