function plot_pair
base=fileparts(mfilename('fullpath')); in=fullfile(base,'kk_pair');
folder=fullfile(fileparts(base),'figures');if ~isfolder(folder),mkdir(folder);end
read=@(n) readtable(fullfile(in,[n '.csv']),'TextType','string','VariableNamingRule','preserve');
A=read('paired_probe');B=read('terminal_forces');C=read('paired_stress');G=read('peak_field');
S=jsondecode(fileread(fullfile(base,'kk_protocol.json')));assert(height(A)==18 && height(B)==384 && height(C)==6);
grey=[89 102 117]/255;purple=[120 81 169]/255;gold=[170 106 0]/255;
group=[0 114 178;213 94 0;0 134 107]/255;
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 20.4],'Color','w','Renderer','painters','PaperUnits','centimeters','PaperSize',[18 20.4],'PaperPosition',[0 0 18 20.4],'InvertHardcopy','off');
ax=pn(f,1);
l1=cur(ax,0:3,[0;S.histories.AB],grey,'-','o');
l2=cur(ax,0:3,[0;S.histories.BA],purple,'--','s');
l3=cur(ax,3:9,[0;S.probe;S.probe],gold,':','^');
xlim(ax,[-.2 9.2]);xticks(ax,0:9);ylim(ax,[-.57 .57]);yticks(ax,[-.5 -.25 0 .25 .5]);
xy(ax,'Path vertex','Load multiplier, {\itq}'); lg(ax,[l1 l2 l3],{'AB','BA','Probes'});
ax=pn(f,2);names=["main","side","weld"];marks={'o','s','^'};
ix=B.event=="start"&B.cycle==1;
for j=1:2
    z=B(ix & startsWith(B.bolt_id,names(j)),:);
    id=str2double(extractAfter(z.bolt_id,"_"));
    l(j)=plot(ax,id,z.delta_N,'LineStyle','none','Marker',marks{j},'MarkerSize',4.0,'MarkerEdgeColor',group(j,:),'MarkerFaceColor','w','LineWidth',1.1);
end
xlim(ax,[-1 74]);xticks(ax,[1 12 24 36 48 60 72]);m=max(abs(B.delta_N(ix)));
if m<=0,m=.1;end
ylim(ax,1.14*[-m m]);yline(ax,0,'-','Color',[.65 .70 .74],'LineWidth',.8,'HandleVisibility','off');
xy(ax,'Bolt number within group','Axial force difference (N)');lg(ax,l,{'Main bolts','Side bolts'});
for k=1:2
    ax=pn(f,2+k);
    if k==1
        fields={'CSHEAR_increment_rms_MPa','projected_increment_rms_MPa','model_increment_rms_MPa'};
        keys={'Vector','Projected','Slider'};ylabelname='Shear contrast (kPa)';
    else
        fields={'CPRESS_absolute_rms_MPa','CPRESS_increment_rms_MPa'};keys={'Absolute','Increment'};
        ylabelname='Pressure contrast (kPa)';
    end
    cols=[grey;purple;gold];styles={'-','--',':'}; upper=0;ll=gobjects(1,numel(fields));
    for j=1:numel(fields)
        for r=1:2
            z=A(A.cycle==r,:);
            v=1000*z.(fields{j});upper=max([upper;v]);
            ll(j)=cur(ax,z.sample+(r-1)*10,v,cols(j,:),styles{j},marks{j});
            set(ll(j),'MarkerSize',4.7-.6*(j-1));
        end
    end
    upper=max(1e-6,upper);
    xlim(ax,[-.45 18.45]);ylim(ax,[-.045 1.14]*upper);xticks(ax,[0 2 4 6 8 10 12 14 16 18]);xticklabels(ax,{'0','2','4','6','8','0','2','4','6','8'});
    xline(ax,9,'-','Color',[.7 .7 .7],'LineWidth',.8,'HandleVisibility','off');
    xy(ax,'Sample in each probe cycle',ylabelname);lg(ax,ll,keys);
end
ax=pn(f,5);z=G(G.cycle==1,:);v=z.shear_increment_difference_MPa*1000;
q=v>0; assert(any(q));
set(ax,'YGrid','off');
scatter(ax,z.x_mm(~q),z.y_mm(~q),3,[.72 .75 .79],'filled');
scatter(ax,z.x_mm(q),z.y_mm(q),4.6,v(q),'filled');
axis(ax,'equal');xlim(ax,[-770 770]);ylim(ax,[-770 770]);xticks(ax,[-700 0 700]);yticks(ax,[-700 0 700]);
xy(ax,'{\itx} (mm)','{\ity} (mm)'); colormap(ax,parula(128));set(ax,'ColorScale','log');
span=10.^[floor(log10(min(v(q)))) ceil(log10(max(v(q))))];if span(2)>span(1),clim(ax,span);end
ax.Units='centimeters';ax.Position=[1.56 1.37 4.75 4.20];
h1_vector_scale(f,[6.52 1.37 .22 4.2],clim(ax),parula(128),'log','Shear difference (kPa)');
ax=pn(f,6);v=zeros(2,3);
for j=1:3
    for r=1:2,v(r,j)=C.max_abs_range_difference_MPa(C.cycle==r&C.group==names(j))*1000;end
end
gb=bar(ax,1:2,v,.8,'grouped');
for j=1:3,set(gb(j),'FaceColor',group(j,:),'EdgeColor','none');end
xlim(ax,[.45 2.55]);xticks(ax,[1 2]);ylim(ax,[0 1.14*max(v(:))]);
xy(ax,'Probe cycle','Peak range difference (kPa)');lg(ax,gb,{'Main','Side','Weld'});
drawnow; savefig(f,fullfile(folder,'Figure_S5.fig'));
print(f,fullfile(folder,'Figure_S5.pdf'),'-dpdf','-painters');
print(f,fullfile(folder,'Figure_S5.png'),'-dpng','-r300');close(f);
fprintf('Figure_S5 exported from %d matched probe ratings in MATLAB %s\n',height(A),version);
end
function a=pn(f,k)
x=[1.76 10.7];y=[15.02 8.20 1.37];u=x(1+mod(k-1,2));v=y(ceil(k/2));
a=axes(f,'Units','centimeters','Position',[u v 6.79 4.20],'FontName','Times New Roman','FontSize',9,'LineWidth',.8,'TickDir','out','Box','off','TickLength',[.017 .017],'XColor',[.13 .16 .2],'YColor',[.13 .16 .2],'YGrid','on','GridColor',[.53 .63 .69],'GridAlpha',.25,'Layer','top');
a.Toolbar.Visible='off';hold(a,'on');
annotation(f,'textbox','Units','centimeters','Position',[u-1.64 v+4.39 1.0 .65],'String',sprintf('(%c)',96+k),'FontName','Times New Roman','FontSize',11,'FontWeight','bold','EdgeColor','none','Margin',0,'VerticalAlignment','middle','HorizontalAlignment','left','FitBoxToText','off');
end
function h=cur(ax,x,y,col,s,m)
h=plot(ax,x,y,'LineStyle',s,'LineWidth',1.5,'Color',col,'Marker',m,'MarkerSize',4.3,'MarkerFaceColor','w','MarkerEdgeColor',col);
end
function xy(ax,x,y)
xlabel(ax,x,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
ylabel(ax,y,'Interpreter','tex','FontName','Times New Roman','FontSize',9);
end
function lg(ax,h,keys)
p=ax.Position;l=legend(ax,h,keys,'Box','off','Orientation','horizontal','NumColumns',numel(keys),'FontSize',9,'FontName','Times New Roman','Interpreter','none','AutoUpdate','off','Units','centimeters');l.ItemTokenSize=[15 9];drawnow;q=l.Position;
l.Position=[p(1)+(p(3)-q(3))/2 p(2)+p(4)+.19 q(3) q(4)];ax.Position=p;
end
