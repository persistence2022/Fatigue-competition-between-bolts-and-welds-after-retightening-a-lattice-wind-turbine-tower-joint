function draw_competing_limits(p,dest)
get=@(s) readtable(fullfile(p,s+".csv"),'TextType','string');
T=get('critical_limits'); E=get('exclusion_cases'); D=get('clearance_curve');
g=[89 102 117]/255;u=[120 81 169]/255;blue=[0 114 178]/255;
orange=[213 94 0]/255;green=[0 134 107]/255;
cat=[blue;orange;green];names=["DNV_normal","DNV_sector"];
f=figure('Visible','off','Color','white','Units','centimeters','Position',[1 1 18 14.6], ...
    'PaperUnits','centimeters','PaperSize',[18 14.6],'PaperPosition',[0 0 18 14.6], ...
    'Renderer','painters','InvertHardcopy','off');
a=panel(f,1); q=T(T.n==44000&T.weld=="DNV_normal"&T.arm=="R",:);
choices=["W3","F1"];markers={'o','s'};x=1:3;
for j=1:2
    v=q(q.bolt==choices(j),:); h=[v.other_main,v.side,v.weld_horizon]/v.target_keep;
    for k=1:3
        face='w'; if j==1,face=cat(k,:);end
        plot(a,k+(j-1.5)*.17,h(k),markers{j},'MarkerEdgeColor',cat(k,:), ...
            'MarkerFaceColor',face,'MarkerSize',6.1,'LineWidth',1.5);
    end
    face='w';if j==1,face=g;end
    l(j)=plot(a,nan,nan,markers{j},'Color',g,'MarkerFaceColor',face,'LineWidth',1.5);
end
ll=yline(a,1.10,'--','Color',u,'LineWidth',1.1);
set(a,'XTick',x,'XTickLabel',{'Other main','Side','Weld'},'YScale','log','YMinorGrid','off','YLim',[1e-6 8],'XLim',[.55 3.45]);
yticks(a,10.^(-6:2:0));xlabel(a,'Competing group');ylabel(a,'Horizon relative to bolt 04');
place(a,[l ll],{'W3','F1','1.10'});

a=panel(f,2);cols=[g;u];ages=[43500 44000];x=0:3;h=gobjects(1,2);
for j=1:2
    v=sortrows(E(E.n==ages(j)&E.arm=="R"&E.bolt=="W3"&E.weld=="DNV_normal",:),'excluded_code');
    w=sortrows(E(E.n==ages(j)&E.arm=="R"&E.bolt=="W3"&E.weld=="DNV_sector",:),'excluded_code');
    assert(height(v)==4&&max(abs(v.gain-w.gain))<1e-10);
    yy=100*(v.gain-1);xx=x+(j-1.5)*.17;
    for k=1:4
        plot(a,[xx(k) xx(k)],[0 yy(k)],'Color',cols(j,:),'LineWidth',1.5);
    end
    h(j)=plot(a,xx,yy,'LineStyle','none','Marker',markers{j},'MarkerFaceColor','w','MarkerEdgeColor',cols(j,:),'LineWidth',1.5,'MarkerSize',5.7);
end
xlabel(a,'Group excluded');ylabel(a,'Gain from clearing bolt 04 (%)');set(a,'XTick',x,'XTickLabel',{'None','Side','Weld','Both'},'XLim',[-.43 3.43],'YLim',[-6 144]);yticks(a,[0 30 60 90 120]);place(a,h,{'43,500','44,000'});

a=panel(f,3);axescol=[green;u];styles={'--','-'};ids={'Normal','Sector'};
for j=1:2
    for k=1:2
        v=T(T.arm=="R"&T.n==ages(k)&T.bolt=="W3"&T.weld==names(j),:);
        xx=100*v.side_rate_fraction;yy=100*v.weld_rate_fraction;
        plot(a,[0 xx xx],[yy yy 0],'Color',axescol(j,:),'LineWidth',1.5,'LineStyle',styles{k});
        plot(a,xx,yy,markers{k},'MarkerSize',5,'LineWidth',1.2,'MarkerEdgeColor',axescol(j,:),'MarkerFaceColor','w');
    end
end
h1=plot(a,nan,nan,'-','Color',axescol(1,:),'LineWidth',1.5);
h2=plot(a,nan,nan,'-','Color',axescol(2,:),'LineWidth',1.5);
h3=plot(a,nan,nan,'--o','Color',g,'LineWidth',1.3,'MarkerSize',4,'MarkerFaceColor','w');
h4=plot(a,nan,nan,'-s','Color',g,'LineWidth',1.3,'MarkerSize',4,'MarkerFaceColor','w');
xlim(a,[0 .405]);ylim(a,[0 .49]);xticks(a,0:.1:.4);yticks(a,0:.1:.4);
xlabel(a,'Side bolt rate retained (%)');ylabel(a,'Weld rate retained (%)');place(a,[h1 h2 h3 h4],[ids,{'43,500','44,000'}],2);

a=panel(f,4);
for j=1:2
    q=sortrows(D(D.weld==names(j),:),'clear_ppm');
    v=T(T.arm=="R"&T.n==44528&T.bolt=="W3"&T.weld==names(j),:);
    h(j)=plot(a,q.clear_ppm,100*(q.gain-1),styles{3-j},'Color',axescol(j,:),'LineWidth',1.5);
    plot(a,1e6*v.alpha_cap,100*(v.gain-1),markers{j},'MarkerEdgeColor',axescol(j,:), ...
        'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1.3);
end
h3=yline(a,10,':','Color',g,'LineWidth',1.2);
xlim(a,[0 35]);ylim(a,[-5 141]);xticks(a,0:7:35);yticks(a,[0 30 60 90 120]);
xlabel(a,'Prior damage removed from bolt 04 (ppm)');ylabel(a,'Gain from clearing damage (%)');place(a,[h h3],{'Normal','Sector','10%'});
drawnow;savefig(f,fullfile(dest,'Figure_10.fig'));print(f,fullfile(dest,'Figure_10.pdf'),'-dpdf','-painters');print(f,fullfile(dest,'Figure_10.png'),'-dpng','-r360');close(f);
end
function a=panel(f,k)
x=[1.8 10.75];y=[8.64 1.48];xx=x(1+mod(k-1,2));yy=y(ceil(k/2));
a=axes(f,'Units','centimeters','Position',[xx yy 6.65 4.24], ...
    'FontName','Times New Roman','FontSize',9,'Box','off','TickDir','out','LineWidth',.8,...
    'YGrid','on','GridColor',[.58 .64 .71],'GridAlpha',.24,'Layer','top','TickLength',[.018 .018]);
a.Toolbar.Visible='off';hold(a,'on');
annotation(f,'textbox','Units','centimeters','Position',[xx-1.68 yy+4.72 .9 .60], ...
    'String',sprintf('(%c)',k+96),'FontName','Times New Roman','FontSize',11, ...
    'FontWeight','bold','EdgeColor','none','Margin',0);
end
function place(a,hs,labels,ncol)
if nargin<4,ncol=numel(labels);end
p=a.Position;lg=legend(a,hs,labels,'FontName','Times New Roman','FontSize',9, ...
    'NumColumns',ncol,'Orientation','horizontal','Box','off','AutoUpdate','off','Units','centimeters');
lg.ItemTokenSize=[13 8];drawnow;box=lg.Position;
lg.Position=[p(1)+(p(3)-box(3))/2 p(2)+p(4)+.16 box(3) box(4)];a.Position=p;
end
