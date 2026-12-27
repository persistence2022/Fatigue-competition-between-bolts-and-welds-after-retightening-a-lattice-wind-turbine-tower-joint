function draw_measurement_witness(d,dest)
q=d;
get=@(p)readtable(p,'TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
G=get(fullfile(fileparts(fileparts(d)),'Inputs','intervention','bolt_inputs.csv'));
G=G(startsWith(G.bolt_id,"main"),:);G.id=str2double(extractAfter(G.bolt_id,"_"));
G.role=repmat("other",height(G),1);G.role(G.id==3)="target";G.role(ismember(G.id,[1 2 4 20 21 23]))="competitor"; W=get(fullfile(q,'sensor_witness.csv'));
T=get(fullfile(q,'sensor_counterexample_points.csv')); R=get(fullfile(q,'sensor_report_precision.csv'));

blue=[0 114 178]/255; purple=[120 81 169]/255; gray=[89 102 117]/255; pale=[173 183 195]/255; ink=[34 48 65]/255;
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 14.2],...
 'PaperUnits','centimeters','PaperSize',[18 14.2],'PaperPosition',[0 0 18 14.2],...
 'Renderer','painters','DefaultTextFontName','Times New Roman','DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontSize',9);
x=panel(f,[24 87 61 44],'a');hold(x,'on')
a=linspace(0,2*pi,289);plot(x,.621*cos(a),.621*sin(a),'-','LineWidth',.8,'Color',pale)
other=G.role=="other";req=G.role=="competitor";target=G.role=="target";
h=plot(x,G.cx(other)/1000,G.cy(other)/1000,'o','MarkerFaceColor','w','Color',pale,'MarkerSize',3.4,'LineWidth',.9);
h2=plot(x,G.cx(req)/1000,G.cy(req)/1000,'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4.4,'LineWidth',1.1);
h3=plot(x,G.cx(target)/1000,G.cy(target)/1000,'d','Color',purple,'MarkerFaceColor',purple,'MarkerSize',6.4,'LineWidth',1.1);
for i=find(req|target)'
 px=G.cx(i)/1000;py=G.cy(i)/1000;rr=hypot(px,py);
 xx=.792*px/rr;yy=.792*py/rr;
 plot(x,[px*1.07 xx*.92],[py*1.07 yy*.92],'-','LineWidth',.6,'Color',gray)
 if target(i),clr=purple;else,clr=ink;end
 text(x,xx,yy,sprintf('%02d',G.id(i)),'HorizontalAlignment','center','VerticalAlignment','middle','Color',clr,'FontSize',9)
end
set(x,'DataAspectRatio',[1 1 1],'XLim',[-.86 .86],'YLim',[-.88 .76],'XTick',[-.5 0 .5],'YTick',[-.5 0 .5],'XGrid','off','YGrid','off');
xlabel(x,'{\itX} (m)');ylabel(x,'{\itY} (m)')
leg(x,[h3 h2 h],{'Target','Required','Other'},[16 131.5 71 6.4])
x=panel(f,[110 87 63 44],'b');
z=sortrows(T(T.centre==-150 & T.target_measured_branch==1,:),'bolt_id');z=z(ismember(z.bolt_id,[1 2 4 20 21 23]),:);
for j=1:height(z)
 y=7-j;
 plot(x,[z.min_unknown(j) z.min_reported(j)]/1000,[y y],'-','Color',pale,'LineWidth',1.5)
 un=plot(x,z.min_unknown(j)/1000,y,'o','Color',gray,'MarkerSize',4.8,'MarkerFaceColor','w','LineWidth',1.3);
 kn=plot(x,z.min_reported(j)/1000,y,'s','Color',blue,'MarkerSize',3.7,'MarkerFaceColor',blue,'LineWidth',1.2);
end
ref=z.demand(1)/1000;plot(x,[ref ref],[.5 6.5],':','Color',ink,'LineWidth',1.25)
text(x,11.9,6.14,sprintf('-%.4f blocks',abs(z.margin_unknown(1))),'HorizontalAlignment','right','VerticalAlignment','bottom','FontSize',9,'Color',gray)
text(x,13.1,2.10,sprintf('+%.4f blocks',z.margin_reported(z.bolt_id==21)),'HorizontalAlignment','left','VerticalAlignment','bottom','FontSize',9,'Color',blue)
set(x,'XLim',[0 25],'XTick',0:5:25,'YLim',[.5 6.5],'YTick',1:6,'YTickLabel',flip(compose('%02d',z.bolt_id)),...
 'XGrid','on','YGrid','off');
ylabel(x,'Competing main bolt');xlabel(x,'Lower remaining life (10^3 blocks)')
leg(x,[un kn],{'Unknown','Reported'},[115 131.5 53 6.4])
x=panel(f,[24 19.5 61 44],'c');
w=W(W.centre==-150,:);u=w(w.removed==0,:);v=sortrows(w(w.removed>0,:),'removed');assert(height(v)==7 && height(u)==1)
gain=100*([u.gain;v.gain]-1);y=8:-1:1;
for j=1:8
 if j==1,clr=purple;m='d';else,clr=blue;m='o';end
 plot(x,[0 gain(j)],[y(j) y(j)],'-','Color',clr,'LineWidth',1.5)
 plot(x,gain(j),y(j),m,'Color',clr,'MarkerFaceColor','w','MarkerSize',4.2,'LineWidth',1.3)
end
plot(x,[10 10],[.5 8.5],':','Color',ink,'LineWidth',1.25)
set(x,'XLim',[-.50 11.4],'XTick',[0 2.5 5 7.5 10],'YLim',[.5 8.5],'YTick',1:8,...
 'YTickLabel',flip(["None";compose('%02d',v.removed)]),'XGrid','on','YGrid','off')
ylabel(x,'Omitted main bolt');xlabel(x,'Guaranteed gain (%)')
x=panel(f,[110 19.5 63 44],'d');
for center=[-150 150]
 z=sortrows(R(R.centre==center & R.radius<=10 & mod(round(R.radius*20),10)==0,:),'radius');
 assert(max(abs(z.seven-z.whole))<1e-13)
 if center==-150
  h1=plot(x,z.radius,100*(z.seven-1),'-o','Color',purple,'MarkerSize',6,'MarkerFaceColor','w','LineWidth',1.5);
  h0=plot(x,z.radius,100*(z.unmeasured_target-1),':^','Color',gray,'MarkerSize',4.1,'MarkerFaceColor','w','LineWidth',1.5);
 else
  h2=plot(x,z.radius,100*(z.seven-1),'--s','Color',blue,'MarkerSize',2.8,'MarkerFaceColor',blue,'LineWidth',1.5);
 end
end
plot(x,[-.3 10.3],[10 10],':','Color',ink,'LineWidth',1.25)
set(x,'XLim',[-.3 10.3],'XTick',[0 2.5 5 7.5 10],'YLim',[-.5 11.4],'YTick',[0 2.5 5 7.5 10],'YGrid','on')
xlabel(x,'Report half-width (°)');ylabel(x,'Guaranteed gain (%)')
leg(x,[h1 h2 h0],{'-150°','+150°','03 unknown'},[101.8 66.0 75.6 6.4])
drawnow;savefig(f,fullfile(dest,'Figure_S29.fig'))


close(f)
end
function x=panel(f,r,k)
x=axes(f,'Units','centimeters','Position',r/10,'Box','off','TickDir','out','LineWidth',.8,'FontSize',9,...
 'TickLength',[.018 .018],'XColor',[.14 .18 .24],'YColor',[.14 .18 .24],'GridColor',[.84 .87 .9],...
 'GridAlpha',1,'GridLineStyle',':','LabelFontSizeMultiplier',1,'Layer','top');
hold(x,'on');if r(1)<90,x0=2;else,x0=92;end
annotation(f,'textbox','Units','centimeters','Position',[x0,r(2)+r(4)+.6,10,7]/10,'String',['(' k ')'],...
 'LineStyle','none','FontName','Times New Roman','FontWeight','bold','FontSize',11,'Margin',0,'VerticalAlignment','middle','FitBoxToText','off');
end
function leg(x,handles,s,r)
h=legend(x,handles,s);
set(h,'Box','off','Orientation','horizontal','Units','centimeters','FontName','Times New Roman','FontSize',9,...
 'ItemTokenSize',[13 7],'Position',r/10,'AutoUpdate','off')
end
