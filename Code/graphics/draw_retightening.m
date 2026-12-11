function draw_retightening(sn,dest)
c=palette;Z=readtable(fullfile(sn,'profiles.csv'),'TextType','string');
st={'-','--',':'};mk={'o','s','^'};
Y=readtable(fullfile(sn,'fig12_gain.csv'),'TextType','string');
H=readtable(fullfile(sn,'transition_ledger.csv'),'TextType','string');
K=readtable(fullfile(sn,'channel_summary.csv'),'TextType','string');
f=sheet;a=frame(f,1); q=Y(Y.resistance=="W3"&Y.account=="joined"&Y.weld=="normal",:); ns=[43500 44000];z=zeros(2,2);
for j=1:2,t=q(q.old_blocks==ns(j),:);v=Z(Z.n==ns(j)&Z.phi==0&Z.weld=="DNV_normal",:);z(j,:)=[v.gain,t.factor_gain];end
bars=bar(a,1:2,z,.78,'grouped');bars(1).FaceColor=c.g;bars(2).FaceColor=c.p;set(a,'XTick',1:2,'XTickLabel',{'43,500','44,000'},'XLim',[.48 2.52]);xlabel(a,'Prior reference blocks');ylabel(a,'Clear / retain horizon');leg(a,{'Uniform block','Local probe'})
a=frame(f,2);sel=["main_W3","side_W3","weld_DNV_normal"];yy=zeros(3,2);for j=1:3,t=K(K.channel==sel(j),:);yy(j,:)=[t.operation_peak,t.R_probe_peak];end
for j=1:3
 plot(a,[j j],yy(j,:),'Color',[.67 .72 .75],'LineWidth',1.2,'HandleVisibility','off');
end
plot(a,1:3,yy(:,1),'s','Color',c.p,'MarkerSize',5,'MarkerFaceColor',c.p);
plot(a,1:3,yy(:,2),'o','Color',c.g,'MarkerSize',5,'MarkerFaceColor','w');set(a,'YScale','log','YMinorGrid','off','XLim',[.85 3.15],'XTick',1:3,'XTickLabel',{'Main','Side','Weld toe'});ylabel(a,'Peak damage per record');xlabel(a,'Fixed-point population');leg(a,{'Adjustment','Probe'})
a=frame(f,3);p=["prior","after_op_finite","after_first_joined"];cs=[c.g;c.p;c.b];for j=1:3,t=H(H.channel=="main_W3"&strcmpi(string(H.clear),"false")&H.phase==p(j)&H.old_blocks>=44523&H.old_blocks<=44532,:);series(a,t.old_blocks-44520,1e4*(1-t.peak_utilization),cs(j,:),st{j},mk{j},1);end
yline(a,0,':','Color',c.k);xlabel(a,'Blocks beyond 44,520');ylabel(a,'Damage headroom (10^{-4})');leg(a,{'Prior','Adjusted','First probe'})
a=frame(f,4); a1=["joined","split","omit"];cs=[c.b;c.p;c.g]; Y=readtable(fullfile(sn,'same_field_decisions.csv'),'TextType','string');Y=Y(strcmpi(string(Y.virtual_clear_04),"true"),:);
for j=1:3,t=Y(Y.resistance=="W3"&Y.weld=="normal"&Y.account==a1(j)&Y.old_blocks>=44523&Y.old_blocks<=44528,:);assert(height(t)==6);series(a,t.old_blocks-44520,100*(t.gain_only_04-1),cs(j,:),st{j},mk{j},1);end
xlabel(a,'Blocks beyond 44,520');ylabel(a,'Gain at fixed local field (%)');set(a,'XLim',[2.75 8.2]);leg(a,{'Joined','Split','Omitted'});ship(f,dest,'Figure_9')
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
