function draw_observation_counts(d,dest)
c=palette;sb=readtable(fullfile(d,'sensor_budget.csv') ,'TextType','string','Encoding','UTF-8');
C=jsondecode(fileread(fullfile(fileparts(fileparts(d)),'Inputs','competition','config.json')));
f=sheet;a=frame(f,1);t=sb(sb.old=="L1"&sb.future=="L1"&sb.x==.9&sb.radius==0,:);
series(a,t.centre,t.allKnown,c.b,'-','o',12);series(a,t.centre,t.targetOnly,c.o,'--','s',12);series(a,t.centre,t.bestOne,c.p,':','^',16);set(a,'YScale','log');angular(a,'Measured centre (°)','Horizon ratio');leg(a,{'All','Target','Best one'})
a=frame(f,2);t=sb(sb.old=="L1"&sb.future=="L1"&sb.x==.9&sb.radius==0,:);
ok=t.minSensors>=0;
plot(a,t.centre(ok),t.minSensors(ok),'o','Color',c.b,'MarkerSize',3.4,'MarkerFaceColor',c.b);
plot(a,t.centre(~ok),-ones(nnz(~ok),1),'x','Color',c.g,'MarkerSize',3.4);
yline(a,-.5,':','Color',[.75 .78 .8]);
set(a,'YTick',[-1 0 1 3 5 7],'YTickLabel',{'N/A','0','1','3','5','7'},'YLim',[-1.55 7.5]);
angular(a,'Measured centre (°)','Minimum measured shanks')
a=frame(f,3);t=sb(sb.old=="W225"&sb.future=="U",:);yy=histcounts(t.minSensors,[-1.5 -.5 .5 1.5 25]);bar(a,1:4,yy,.58,'FaceColor',c.b);set(a,'XTick',1:4,'XTickLabel',{'N/A','0','1','2+'});ylabel(a,'Number of reports');xlabel(a,'Minimum measured shanks')
a=frame(f,4);t=sb(sb.old=="L1"&sb.future=="L1",:);yy=arrayfun(@(x)sum(t.minSensors==x),-1:7);bar(a,-1:7,yy,.65,'FaceColor',c.p);set(a,'XTick',-1:7,'XTickLabel',{'N/A','0','1','2','3','4','5','6','7'});xlabel(a,'Minimum measured shanks');ylabel(a,'Number of reports');ship(f,dest,'Figure_12')
f=sheet; ns=["W225","W225","L0","L1"];fs=["U","W225","L0","L1"];
for i=1:4
 a=frame(f,i);t=sb(sb.old==ns(i)&sb.future==fs(i),:);xs=unique(t.x);v=zeros(numel(xs),3);
 for j=1:numel(xs),q=t(t.x==xs(j),:);v(j,:)=[sum(q.minSensors>=0),sum(q.minSensors>=0&q.minSensors<=1),sum(q.targetOnly>C.tau+C.tie)];end
 series(a,xs,v(:,1),c.b,'-','o',1);series(a,xs,v(:,2),c.g,'--','s',1);series(a,xs,v(:,3),c.p,':','^',1);
 ylabel(a,'Reports above target');xlabel(a,'Prior exposure fraction');leg(a,{'Full','Best one','Target only'})
end
ship(f,dest,'Figure_S10')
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
