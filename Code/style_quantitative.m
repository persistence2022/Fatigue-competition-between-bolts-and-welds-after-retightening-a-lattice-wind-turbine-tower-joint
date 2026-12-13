function style_quantitative(source,destination,subset,audit)
if nargin<3 || isempty(subset), subset=strings(0); end
if nargin<4, audit=''; end
if ~isfolder(destination),mkdir(destination);end
if ~isempty(audit)&&~isfolder(audit),mkdir(audit);end
items=dir(fullfile(source,'**','Figure_*.fig'));
assert(~isempty(items),'No source figures');
for z=1:numel(items)
    [~,name]=fileparts(items(z).name);
    if ~isempty(subset)&&~ismember(string(name),string(subset)),continue,end
    path=fullfile(items(z).folder,items(z).name);
    assert(~strcmpi(path,fullfile(destination,items(z).name)));
    f=openfig(path,'new','invisible');
    guard=onCleanup(@()delete(f(isgraphics(f))));
    f.Units='centimeters';f.PaperUnits='centimeters';f.Renderer='painters';drawnow
    delete(findall(f,'Tag','PanelKey'));
    paper=f.PaperSize;f.PaperPosition=[0 0 paper];
    ax=orderedAxes(f);n=numel(ax);assert(ismember(n,[4 6]));
    for k=1:n, padMarkers(ax(k),name,k);end
    before=values(ax); r=struct('name',name,'paper',paper,'dataObjects',size(before,1));
    L=cell(1,n); P=zeros(n,4); B=zeros(n,4);
    for k=1:n
        a=ax(k); assert(isempty(a.Title.String));configure(a,name,k);L{k}=a.Legend;
        a.FontName='Times New Roman';a.FontSize=9;a.LineWidth=.8;
        a.YMinorGrid='off';a.XMinorGrid='off';
        a.GridColor=[.84 .88 .91];a.GridAlpha=1;a.GridLineStyle=':';
        a.XLabel.FontName='Times New Roman';a.YLabel.FontName='Times New Roman';
        a.XLabel.FontSize=9;a.YLabel.FontSize=9;
        p=a.Position;B(k,:)=p;
        if ~ismember(string(name),["Figure_4","Figure_S5","Figure_12"])
            roof=paper(2)*(1-floor((k-1)/2)/(n/2));
            gap=.95; if strcmp(name,'Figure_10') && k>2,gap=1.43;end
            p(4)=max(p(4),roof-p(2)-gap);a.Position=p;
        end
        if strcmp(name,'Figure_S1')
            roof=paper(2)*(1-floor((k-1)/2)/2);
            p(4)=roof-p(2)-.36;a.Position=p;
        end
        P(k,:)=p;applyPalette(a,name,k)
        if any(arrayfun(@(h)strcmp(h.Type,'bar'),a.Children)),a.Layer='bottom';end
        if isempty(L{k}),continue,end
        l=L{k};l.Visible='off';l.Units='centimeters';l.FontSize=9;
        labels=string(l.String);
        labels(labels=="Best one")="Best per report";
        if strcmp(name,'Figure_7'),labels(labels=="Open")="Unresolved";end
        l.String=cellstr(labels);
        l.FontName='Times New Roman';l.Box='off';l.Color='none';
        l.ItemTokenSize=[14,8];
        if ~isempty(l.Title.String)
            l.Title.FontName='Times New Roman';l.Title.FontSize=9;l.Title.FontWeight='bold';
        end
        if strcmp(name,'Figure_S1')&&k==2,l.ItemTokenSize=[11 8];end
        if strcmp(name,'Figure_8')&&k==4,l.ItemTokenSize=[12 8];end
        if strcmp(name,'Figure_11')&&k==1,l.ItemTokenSize=[13 8];end
        if strcmp(name,'Figure_12')&&k==2,l.ItemTokenSize=[12 8];end
        l.AutoUpdate='off';
    end
    t=findall(f,'Type','textboxshape');count=0;
    for i=1:numel(t)
        q=t(i);s=string(q.String);
        if ~isscalar(s) || isempty(regexp(s,'^\([a-f]\)$','once')),continue,end
        count=count+1;k=double(char(extractBetween(s,'(',')')))-96;
        q.Units='centimeters';q.FontName='Times New Roman';q.FontSize=11;
        q.FontWeight='bold';q.Margin=0;q.HorizontalAlignment='left';q.VerticalAlignment='middle';
        top=sum(P(k,[2 4]))+.08;
        if strcmp(name,'Figure_S1'),top=top-.59;end
        q.Position=[.10+9*mod(k-1,2) top .85 .61];
    end
    assert(count==n,'Missing panel tags');drawnow
    for k=1:n, r.panel(k).key=localKeys(f,ax(k),name,k,P(k,:));end
    drawnow
    if isempty(audit),png=[tempname '.png'];else,png=fullfile(audit,[name '.png']);end
    print(f,png,'-dpng','-r190','-painters');im=imread(png);
    if isempty(audit),delete(png);end
    mask=min(im(:,:,1:3),[],3)<211;
    dims=zeros(n,2,3);columns=zeros(n,3);
    for trial=1:3
        for k=1:n
            if isempty(L{k}),continue,end
            l=L{k};ng=numel(l.String);opts=[ng 1 ceil(ng/2)];
            cols=opts(trial);columns(k,trial)=cols;
            l.Visible='on';l.Location='northeast';l.Orientation='horizontal';l.NumColumns=cols;
        end
        drawnow
        for k=1:n
            if ~isempty(L{k}),dims(k,:,trial)=L{k}.Position(3:4);end
        end
    end
    for k=1:n
        a=ax(k);p=P(k,:);a.Position=p;r.panel(k).id=char(96+k);
        r.panel(k).before=B(k,:);r.panel(k).axes=p;r.panel(k).dataLimits=[a.XLim a.YLim];
        if isempty(L{k})
            if isempty(r.panel(k).key),r.panel(k).placement='scale or labels';else,r.panel(k).placement='direct';end
            continue
        end
        l=L{k};wh=squeeze(dims(k,:,:))';
        [rect,trial,where]=place(p,wh,mask,paper,k,name);
        r.panel(k).sizes=wh;
        l.NumColumns=columns(k,trial);l.Position=rect;
        r.panel(k).tags=cellstr(string(l.String));r.panel(k).placement=where;
        r.panel(k).planned=rect;r.panel(k).columns=l.NumColumns;
    end
    drawnow
    for k=1:n
        if isempty(L{k}),continue,end
        actual=L{k}.Position;r.panel(k).actual=actual;
        r.panel(k).overlap=hits(mask,actual,paper,.048);
        if any(abs(r.panel(k).planned-actual)>.04),warning('Legend reflow %s %d',name,k);end
        assert(all(actual(1:2)>0)&&all(actual(1:2)+actual(3:4)<paper),'Legend outside figure');
        assert(r.panel(k).overlap==0,'Occupied pixel in %s %d',name,k);
    end
    assert(isequaln(before,values(ax)),'Data changed while styling');
    savefig(f,fullfile(destination,[name '.fig']));
    print(f,fullfile(destination,[name '.pdf']),'-dpdf','-painters');
    print(f,fullfile(destination,[name '.emf']),'-dmeta','-painters');
    if ~isempty(audit)
        g=openfig(fullfile(destination,[name '.fig']),'new','invisible');
        ga=orderedAxes(g);r.reopen=isequaln(before,values(ga));
        r.axesDelta=max(abs(vertcat(ga.Position)-P),[],'all');
        delete(g);assert(r.reopen,'Data changed in saved figure');
        fh=fopen(fullfile(audit,[name '.json']),'w','n','utf-8');fprintf(fh,'%s',jsonencode(r));fclose(fh);
    end
    fprintf('%s\n',name);clear guard
end
end
function ax=orderedAxes(f)
ax=findall(f,'Type','axes');ax=ax(~strcmp(get(ax,'Tag'),'PanelKey'));set(ax,'Units','centimeters');
p=vertcat(ax.Position);ax=ax(p(:,3)>2);p=vertcat(ax.Position);
[~,ix]=sortrows([-round(p(:,2),0),p(:,1)]);ax=ax(ix);
end
function d=values(ax)
d=cell(0,8);props={'XData','YData','ZData','SizeData','Value','Vertices','Faces'};
for k=1:numel(ax)
    a=ax(k);d(end+1,:)={k,a.XLim,a.YLim,a.XScale,a.YScale,a.XDir,a.YDir,a.CLim};
    for j=1:numel(a.Children)
        t=a.Children(j);row=cell(1,8);row{1}=class(t);
        for m=1:numel(props)
            if isprop(t,props{m}),row{1+m}=t.(props{m});end
        end
        d(end+1,:)=row;
        if isprop(t,'CData')&&any(strcmp(t.Type,{'patch','image','surface'}))
            d{end+1,1}=t.CData;
        end
    end
end
end
function applyPalette(a,name,k)
blue=[0 114 178]/255;orange=[213 94 0]/255;purple=[120 81 169]/255;
green=[0 134 107]/255;grey=[89 102 117]/255;
if strcmp(name,'Figure_S10')
    h=a.Legend.PlotChildren;tags=string(a.Legend.String);
    for j=1:numel(h)
        x=h(j);
        switch tags(j)
            case {'Full','All 24'},c=blue;style='-';mark='o';
            case {'Best one','Best per report'},c=purple;style=':';mark='^';
            case 'Target only',c=orange;style='--';mark='s';
            otherwise,continue
        end
        x.Color=c;x.MarkerEdgeColor=c;x.Marker=mark;x.LineStyle=style;
        sizes=[6.4 4.7 3.1];x.MarkerSize=sizes(j);x.MarkerFaceColor='none';
    end
elseif strcmp(name,'Figure_6')&&k==1
    h=a.Legend.PlotChildren;
    set(h(1),'Color',blue,'MarkerEdgeColor',blue,'MarkerFaceColor',blue,'Marker','o','MarkerSize',3.9,'LineStyle','-');
    set(h(2),'Color',grey,'MarkerEdgeColor',grey,'MarkerFaceColor','w','Marker','d','MarkerSize',4.45,'LineStyle','--');
elseif strcmp(name,'Figure_13')&&k==2
    h=a.Legend.PlotChildren;
    set(h(1),'Color',grey,'MarkerEdgeColor',grey,'Marker','o','LineStyle','-');
    set(h(2),'Marker','^','LineStyle',':');
    set(h(3),'Color',blue,'MarkerEdgeColor',blue,'Marker','s','LineStyle','--');
elseif strcmp(name,'Figure_S5')&&k==2
    h=a.Legend.PlotChildren;
    set(h(1),'Color',blue,'MarkerEdgeColor',blue,'MarkerSize',4.8,'MarkerFaceColor','none');
    set(h(2),'Color',orange,'MarkerEdgeColor',orange,'MarkerSize',3,'MarkerFaceColor','none');
elseif strcmp(name,'Figure_S8')
    h=a.Legend.PlotChildren;
    set(h(1:2),'LineStyle','none','LineWidth',1.1,'MarkerFaceColor','none');
    z=a.Children;set(z([3:2:11 13]),'MarkerFaceColor','none');
    set(z([4:2:12 14:18]),'LineStyle','-','LineWidth',1.45);
    set(z([1 3:2:11]),'MarkerSize',3.2,'LineWidth',.91);
    set(z([2 13]),'MarkerSize',3.85,'LineWidth',.98);
elseif strcmp(name,'Figure_S6')&&ismember(k,[1 2 4])
    h=a.Legend.PlotChildren;
    h(1).MarkerSize=5.45;h(2).MarkerSize=3.1;h(2).MarkerFaceColor='none';
elseif strcmp(name,'Figure_9')&&k==3
    h=a.Legend.PlotChildren;
    h(2).MarkerSize=5.3;h(3).MarkerSize=3.25;h(3).MarkerFaceColor='none';
elseif strcmp(name,'Figure_10')&&k>1
    if k>2&&max(abs(a.Legend.PlotChildren(1).Color-blue))<1e-6,return,end
    if k==2,old=[grey;purple];new=[blue;orange];else,old=[green;purple];new=[blue;green];end
    for j=1:numel(a.Children)
        x=a.Children(j);if ~strcmp(x.Type,'line'),continue,end
        for field={'Color','MarkerEdgeColor'}
            v=x.(field{1});if ~isnumeric(v),continue,end
            idx=find(max(abs(old-v),[],2)<1e-6,1);if ~isempty(idx),x.(field{1})=new(idx,:);end
        end
    end
elseif strcmp(name,'Figure_S7')&&k==4
    h=a.Legend.PlotChildren;
    set(h(2),'Marker','^','LineStyle',':');
    x=h(3);x.Color=blue;x.MarkerEdgeColor=blue;x.Marker='d';x.LineStyle='-.';
end
end

function [rect,t,where]=place(p,wh,mask,paper,k,name)
order=[2 1 3];if wh(2,2)>1.72,order=[3 1 2];end
if ismember(string(name),["Figure_S8","Figure_S4"]),order=[1 2 3];end
if strcmp(name,'Figure_S8'),order=[3 1 2];end
id=string(name)+"_"+string(k);

if ismember(id,["Figure_7_3","Figure_9_3","Figure_10_4","Figure_12_3","Figure_S7_1","Figure_S7_2"]),order=[2 3 1];end
pad=[.16 .14];edge=.099;
if ismember(id,["Figure_3_1","Figure_11_1","Figure_12_2","Figure_S1_1","Figure_S1_2","Figure_S1_3","Figure_S1_4"]),pad=[.09 .08];edge=.063;end
xy=[1 1;0 1;1 0;0 0;.5 1;.5 0;1 .5;0 .5;.5 .5;.25 1;.75 1;.25 0;.75 0];
if id=="Figure_3_1",xy=[.5 .046;.5 0;xy];order=[1 2 3];end
if ismember(id,["Figure_11_1","Figure_12_2","Figure_S1_1","Figure_S1_2","Figure_S1_3","Figure_S1_4"]),xy=[.5 1;xy];order=[1 3 2];end
if ismember(id,["Figure_S1_1","Figure_S1_3","Figure_S1_4"]),xy=[.5 .91;xy];end
if id=="Figure_S1_2",order=[3 2 1];end
if id=="Figure_6_3",xy=[1 0;xy];end
if id=="Figure_S5_5",xy=[.5 .5;xy];end
if id=="Figure_4_5",xy=[1 .79;1 .68;xy];end
if id=="Figure_4_6",xy=[1 1;xy];end
if id=="Figure_12_1",xy=[.5 .5;xy];end
if id=="Figure_10_1",xy=[0 0;1 .78;xy];end
if id=="Figure_10_3",xy=[.34 .71;.20 .72;xy];end
if id=="Figure_12_3",xy=[.45 .46;.45 .30;xy];end
if id=="Figure_11_2",xy=[.5 1;xy];end

if strcmp(name,'Figure_S10'),xy=[0 1;xy];end
if strcmp(name,'Figure_S8'),xy=[.5 1;xy];end
for depth=1:2
    if depth==2
        [xx,yy]=meshgrid(0:.04:1,1:-.04:0);
        candidates=[xx(:) yy(:)];
        cost=min(candidates(:,1),1-candidates(:,1))+.75*(1-candidates(:,2));
        [~,ix]=sort(cost);xy=candidates(ix,:);
    end
    for t=order
        sz=wh(t,:);area=p(3:4)-sz-2*pad;
        if any(area<=0)||sz(2)>.49*p(4),continue,end
        for j=1:size(xy,1)
            rect=[p(1:2)+pad+area.*xy(j,:) sz];
            if hits(mask,rect,paper,edge)==0,where='inside';return,end
        end
    end
end
t=1;if wh(1,1)>7.8,t=3;end
sz=wh(t,:);start=9*mod(k-1,2);
xx=min(start+8.93-sz(1),max(start+1.01,p(1)+(p(3)-sz(1))/2));
rect=[xx sum(p([2 4]))+.215 sz];where='above';
end
function m=hits(mask,r,paper,pad)
[h,w]=size(mask);s=[w h]./paper;
lo=max([1 1],floor((r(1:2)-pad).*s));hi=min([w h],ceil((r(1:2)+r(3:4)+pad).*s));
m=nnz(mask(h+1-hi(2):h+1-lo(2),lo(1):hi(1)));
end

function configure(a,name,k)
id=string(name)+"_"+string(k);
old=a.Legend;
if ~isempty(old), base=old.PlotChildren(:);else, base=gobjects(0);end
h=a.Children; pos=a.Position; keys={}; obj=gobjects(0);
switch id
    case "Figure_7_3"
        obj=[base(1:3);h(1)];keys={'DNV normal','DNV sector','IIW sector','10% gain'};
        assert(h(1).Value==10);h(1).LineWidth=1.1;
    case "Figure_6_4"
        obj=base;keys={'Normal','Sector','10% gain'};
    case {"Figure_4_1","Figure_4_3","Figure_4_4"}
        a.XLabel.String=strrep(strrep(a.XLabel.String,'(deg)','(°)'),'Main bolt azimuth','Main-bolt azimuth');
    case "Figure_4_5"
        assert(isequal([h(4:-1:1).XData],1:4));
        obj=h(4:-1:1);keys={'Six targets','All main','Side','Weld'};
    case "Figure_4_6"
        assert(isequal([h(5:-2:1).XData],1:3));
        obj=h(5:-2:1);keys={'Main','Side','Weld'};
    case "Figure_6_1"
        obj=base;keys={'Prior','Future'};
    case "Figure_6_3"
        obj=base;keys={'Retained','Side bolts','Weld toes'};
    case "Figure_7_4"
        assert(h(1).Value==1);h(1).LineWidth=1.05;h(1).LineStyle=':';
    case "Figure_9_3"
        obj=[base(1:3);h(1)];keys={'Prior','Adjusted','Joint count','Unit damage'};
        assert(h(1).Value==0);h(1).LineWidth=1.1;
    case "Figure_10_1"
        obj=base;keys={'W3','F1','Ratio 1.10'};
    case "Figure_11_1"
        obj=base;keys={'All 24','Target only','Best per report'};
    case "Figure_S2_1"
        obj=base;keys={'AB','BA','±0.5','±3'};
    case "Figure_S4_4"
        obj=base;keys={'Probe 0.5','Probe 3','Bound'};
    case "Figure_S5_5"
        assert(isequal(h(2).CData,[.72 .75 .79]));
        obj=h(2);keys={'Zero'};
    case "Figure_S6_1"
        obj=base;keys={'Slip 0.005','Slip 0.001'};
    case "Figure_S6_2"
        obj=base;keys={'0.005 independent','0.001 independent','0.001 common'};
    case "Figure_S6_4"
        obj=base;keys={'Best gain','Peak damage','Lowest force'};
    case "Figure_S7_4"
        obj=base;keys={'All details','No side bolts','Main bolts only'};
    case {"Figure_S9_1","Figure_S9_2","Figure_S9_3","Figure_S9_4"}
        obj=base;keys={'All details','No weld toes','No side bolts','Main bolts only'};
    case {"Figure_S10_1","Figure_S10_2","Figure_S10_3","Figure_S10_4"}
        obj=base;keys={'All 24','Best per report','Target only'};
    case "Figure_10_4"
        assert(strcmp(h(4).Marker,'o')&&strcmp(h(2).Marker,'square'));
        obj=h([5 3 4 2 1]);keys={'Normal','Sector','Normal cap','Sector cap','10% gain'};
    case "Figure_11_2"
        assert(strcmp(h(3).Marker,'o')&&strcmp(h(2).Marker,'x'));
        obj=h([3 2]);keys={'Certified','Not certified'};
        h(3).MarkerSize=3.25;h(2).MarkerSize=3.6;h(2).LineWidth=.85;
    case "Figure_11_3"
        obj=h(1);keys={'W225 to U'};
    case "Figure_11_4"
        obj=h(1);keys={'L1 to L1'};
    case "Figure_12_2"
        assert(all(h(3).XData==h(3).XData(1))&&strcmp(h(3).LineStyle,':'));
        obj=h([5 4 3]);keys={'Unknown','Reported','Threshold'};
        h(2).Position(1)=10.95;h(2).Position(2)=6.12;
    case "Figure_12_3"
        assert(strcmp(h(16).Marker,'diamond')&&strcmp(h(14).Marker,'o')&&all(h(1).XData==10));
        obj=h([16 14 1]);keys={'All seven','One omitted','10% gain'};
    case "Figure_S1_2"
        assert(strcmp(h(4).Marker,'none')&&strcmp(h(3).Marker,'o')&&strcmp(h(1).Marker,'^'));
        obj=h([3 1 4 2]);keys={'{\itM}_{z} median','{\itF}_{x} median','{\itM}_{z} IQR','{\itF}_{x} IQR'};
    case {"Figure_S1_3","Figure_S1_4"}
        assert(strcmp(h(3).Marker,'.')&&strcmp(h(1).Marker,'diamond'));
        obj=h([3 1 2]);keys={'Record','Median','IQR'};
        dots=findall(a,'Type','line','Marker','.');assert(numel(dots)==7);
        set(dots,'Color',[143 158 179]/255,'MarkerSize',5.5,'MarkerEdgeColor',[143 158 179]/255);
    case "Figure_S3_4"
        obj=h(1);keys={'Maximum error at knots'};
    case {"Figure_S7_1","Figure_S7_2"}
        assert(h(1).Value==10);
        obj=[base(1:3);h(1)];keys={'No rate change','5% rate change','10% rate change','10% gain threshold'};

    case {"Figure_S8_1","Figure_S8_2","Figure_S8_3","Figure_S8_4"}
        assert(strcmp(h(2).Marker,'o')&&strcmp(h(1).Marker,'square'));
        assert(strcmp(h(14).Marker,'none')&&strcmp(h(4).Marker,'none'));
        obj=h([2 1 14 4]);keys={'43,500 no offset','44,000 no offset','43,500 range','44,000 range'};
end
ref=findall(a,'Type','constantline');
for ix=1:numel(ref)
    c=ref(ix);
    if isprop(c,'Alpha'),c.Alpha=1;end
    if c.Value==10||abs(c.Value-1.1)<1e-8
        c.Color=[74 90 110]/255;c.LineWidth=1.05;c.LineStyle=':';
    elseif any(c.Color<.65)
        c.Color=[91 105 120]/255;
    end
end
if ismember(id,["Figure_12_3","Figure_12_4"])
    h(1).Color=[74 90 110]/255;h(1).LineWidth=1.05;
end
if ~isempty(keys)
    l=legend(a,obj,keys,'Location','northeast','FontName','Times New Roman','FontSize',9,...
        'Box','off','Orientation','horizontal','AutoUpdate','off','Units','centimeters');
    if id=="Figure_S1_2",l.Interpreter='tex';else,l.Interpreter='none';end
    if ismember(string(name),["Figure_S9","Figure_S8"])
        conditions={'DNV normal','DNV sector','IIW normal','IIW sector'};
        l.Title.String=conditions{k};
    elseif strcmp(name,'Figure_S10')
        conditions={'W225 to U','W225 to W225','L0 to L0','L1 to L1'};
        l.Title.String=conditions{k};
    end
    a.Position=pos;
end
end
function h=keyText(f,rect,str,align)
h=annotation(f,'textbox','Units','centimeters','Position',rect,'String',str,...
 'FitBoxToText','off','Margin',0,'VerticalAlignment','middle','HorizontalAlignment',align,...
 'Color',[.13 .16 .20],'FontName','Times New Roman','FontSize',9,'LineStyle','none',...
 'Interpreter','none','Tag','PanelKey');
end
function strip(f,a,name,p)
q=findobj(a,'Type','rectangle');assert(numel(q)==9);
cl=vertcat(q.FaceColor);
texts=findobj(a,'Type','text');nums=str2double(string({texts.String}));
[~,ii]=max(sum(cl,2));[~,jj]=min(sum(cl,2));light=cl(ii,:);dark=cl(jj,:);
if strcmp(name,'Figure_13')
    label='Horizon ratio (log scale)';lo='1';hi=sprintf('%.4f',max(nums));sep=3.73;endspace=1.26;
else
    label='Guaranteed cases';lo='0';hi=sprintf('%d',max(nums));sep=3.1;endspace=.65;
end
y=p(2)+p(4)+.395;x=p(1);
keyText(f,[x y-.26 sep-.39 .52],label,'left');
keyText(f,[x+sep-.41 y-.26 .32 .52],lo,'right');
keyText(f,[x+p(3)-endspace+.09 y-.26 endspace+.17 .52],hi,'left');
gr=axes(f,'Units','centimeters','Position',[x+sep y-.11 p(3)-sep-endspace .22],...
    'Visible','off','XLim',[0 1],'YLim',[0 1],'Tag','PanelKey','HitTest','off');
N=64;
for r=1:N
    t=(r-1)/(N-1);
    rectangle(gr,'Position',[(r-1)/N 0 (N-r+1)/N 1],...
        'FaceColor',(1-t)*light+t*dark,'EdgeColor','none','Tag','PanelScale');
end
end
function str=localKeys(f,a,name,k,p)
id=string(name)+"_"+string(k);str='';
switch id
 case "Figure_3_4"
    str='Minimum to maximum';keyText(f,[p(1)+.75 p(2)+p(4)-.48 p(3)-1.50 .44],str,'center');
 case "Figure_4_2"
    str='R+ minus H';keyText(f,[p(1)+p(3)*.5-1.12 p(2)+p(4)*.5-.23 2.24 .46],str,'center');
 case "Figure_4_5"
    str='From H to R+';keyText(f,[p(1)+p(3)-2.8 p(2)+p(4)-.62 2.6 .48],str,'right');
 case "Figure_4_6"
    str='Equal ranges';keyText(f,[p(1)+p(3)*.50-1.17 p(2)+p(4)/2+.055 2.34 .45],str,'center');
 case "Figure_12_4"
    str='10% gain';keyText(f,[p(1)+p(3)-2.19 p(2)+p(4)*10.5/11.9+.035 2.05 .46],str,'right');
 case "Figure_S2_4"
    str='Open symbols below resolution';
    keyText(f,[p(1)+p(3)*.46-1.25 p(2)+.78 2.5 .43],'Open symbols','center');
    keyText(f,[p(1)+p(3)*.46-1.25 p(2)+.39 2.5 .43],'below resolution','center');
 case {"Figure_S5_3","Figure_S5_4"}
    str='Cycle 1 / Cycle 2';
    for j=1:2
        keyText(f,[p(1)+p(3)*(j-.5)/2-.74 p(2)+.47 1.48 .45],['Cycle ' num2str(j)],'center');
    end
 case {"Figure_13_4","Figure_S6_3"}
    strip(f,a,name,p);str='colour scale';
end
end

function padMarkers(a,name,k)
id=string(name)+"_"+string(k);x=a.XLim;y=a.YLim;
switch id
    case "Figure_3_1"
        y=[155 700];a.YTick=200:100:700;
    case "Figure_12_2"
        y=[.5 7.92];
    case {"Figure_S1_1","Figure_S1_2","Figure_S1_3","Figure_S1_4"}
        y=[.45 10.06];
    case "Figure_4_3"
        y=[-12 318];
    case "Figure_6_1"
        y=[-.035 1.06];
    case {"Figure_7_1","Figure_7_2","Figure_7_3","Figure_S6_1","Figure_S6_2","Figure_S6_4","Figure_S7_4","Figure_S9_1","Figure_S9_2","Figure_S9_3","Figure_S9_4"}
        x=[-5 200];y=[-.04*y(2) y(2)];
        if id=="Figure_S6_1",y=[-.32 8.32];end
    case "Figure_7_4"
        y=[.76 39];
    case "Figure_8_1"
        y=[.0048 10];
    case "Figure_8_2"
        x=[-5 200];y=[1 1800];
    case "Figure_8_3"
        x=[-1.2 51.2];
    case "Figure_8_4"
        x=[-5 200];y=[-.13 3.20];
    case "Figure_9_2"
        y=[4e-25 1];
    case "Figure_9_3"
        x=[2 12.25];
    case "Figure_9_4"
        y=[-6 150];
    case "Figure_11_1"
        y=[.985 1.492];a.YTick=1:.1:1.4;a.YMinorTick='off';
    case "Figure_13_1"
        y=[-12 319];
    case "Figure_S4_1"
        y=[-.38 11.6];
    case {"Figure_S7_1","Figure_S7_2"}
        x=[-5 200];
    case "Figure_S7_3"
        x=[-.6 25.6];
    case {"Figure_S10_1","Figure_S10_2","Figure_S10_3","Figure_S10_4"}
        x=[.742 1.008];y=[-.045*y(2) y(2)];
end
if ~isequal(a.XLim,x)
    xt=a.XTick;assert(x(1)<=a.XLim(1)&&x(2)>=a.XLim(2));a.XLim=x;a.XTick=xt;
end
if ~isequal(a.YLim,y)
    yt=a.YTick;assert(y(1)<=a.YLim(1)&&y(2)>=a.YLim(2));a.YLim=y;a.YTick=yt;
end
end
