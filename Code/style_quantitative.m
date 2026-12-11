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
    paper=f.PaperSize;f.PaperPosition=[0 0 paper];
    ax=orderedAxes(f);n=numel(ax);assert(ismember(n,[4 6]));
    before=values(ax); r=struct('name',name,'paper',paper,'dataObjects',size(before,1));
    L=cell(1,n); P=zeros(n,4); B=zeros(n,4);
    for k=1:n
        a=ax(k); assert(isempty(a.Title.String));L{k}=a.Legend;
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
        P(k,:)=p;applyPalette(a,name,k)
        if any(arrayfun(@(h)strcmp(h.Type,'bar'),a.Children)),a.Layer='bottom';end
        if isempty(L{k}),continue,end
        l=L{k};l.Visible='off';l.Units='centimeters';l.FontSize=9;
        labels=string(l.String);
        labels(labels=="Best one")="Best per report";
        if strcmp(name,'Figure_7'),labels(labels=="Open")="Unresolved";end
        l.String=cellstr(labels);
        l.FontName='Times New Roman';l.Box='off';l.Color='none';
        l.ItemTokenSize=[14,8];l.AutoUpdate='off';
    end
    t=findall(f,'Type','textboxshape');count=0;
    for i=1:numel(t)
        q=t(i);s=string(q.String);
        if ~isscalar(s) || isempty(regexp(s,'^\([a-f]\)$','once')),continue,end
        count=count+1;k=double(char(extractBetween(s,'(',')')))-96;
        q.Units='centimeters';q.FontName='Times New Roman';q.FontSize=11;
        q.FontWeight='bold';q.Margin=0;q.HorizontalAlignment='left';q.VerticalAlignment='middle';
        q.Position=[.10+9*mod(k-1,2) sum(P(k,[2 4]))+.08 .85 .61];
    end
    assert(count==n,'Missing panel tags');drawnow
    if isempty(audit),png=[tempname '.png'];else,png=fullfile(audit,[name '.png']);end
    print(f,png,'-dpng','-r190','-painters');im=imread(png);
    if isempty(audit),delete(png);end
    mask=min(im(:,:,1:3),[],3)<207;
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
        if isempty(L{k}),r.panel(k).placement='none';continue,end
        l=L{k};wh=squeeze(dims(k,:,:))';
        [rect,trial,where]=place(p,wh,mask,paper,k,name);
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
ax=findall(f,'Type','axes');set(ax,'Units','centimeters');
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
            case 'Full',c=blue;style='-';mark='o';
            case {'Best one','Best per report'},c=purple;style=':';mark='^';
            case 'Target only',c=orange;style='--';mark='s';
            otherwise,continue
        end
        x.Color=c;x.MarkerEdgeColor=c;x.Marker=mark;x.LineStyle=style;
        sizes=[6.4 4.7 3.1];x.MarkerSize=sizes(j);x.MarkerFaceColor='none';
    end
elseif strcmp(name,'Figure_6')&&k==1
    h=a.Legend.PlotChildren;
    set(h(1),'Color',blue,'MarkerEdgeColor',blue,'Marker','s','LineStyle','--');
    set(h(2),'Color',grey,'MarkerEdgeColor',grey,'Marker','^','LineStyle','-');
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
    set(h,'LineStyle','none','LineWidth',1.1,'MarkerFaceColor','none');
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
if strcmp(name,'Figure_10')&&k==3,order=[];end
xy=[1 1;0 1;1 0;0 0;.5 1;.5 0;1 .5;0 .5;.5 .5;.25 1;.75 1;.25 0;.75 0];
if strcmp(name,'Figure_12')&&k==1,xy=[.5 .5;xy];end
if strcmp(name,'Figure_10')&&k==1,xy=[0 0;xy];end
if strcmp(name,'Figure_S10'),xy=[0 1;xy];end
if strcmp(name,'Figure_S8'),xy=[.5 1;xy];end
for t=order
    sz=wh(t,:);area=p(3:4)-sz-2*[.16 .14];
    if any(area<=0)||sz(2)>.44*p(4),continue,end
    for j=1:size(xy,1)
        rect=[p(1:2)+[.16 .14]+area.*xy(j,:) sz];
        if hits(mask,rect,paper,.105)==0,where='inside';return,end
    end
end
t=1;if wh(1,1)>7.8 || (strcmp(name,'Figure_10')&&k==3),t=3;end
sz=wh(t,:);start=9*mod(k-1,2);
xx=min(start+8.93-sz(1),max(start+1.01,p(1)+(p(3)-sz(1))/2));
rect=[xx sum(p([2 4]))+.215 sz];where='above';
end
function m=hits(mask,r,paper,pad)
[h,w]=size(mask);s=[w h]./paper;
lo=max([1 1],floor((r(1:2)-pad).*s));hi=min([w h],ceil((r(1:2)+r(3:4)+pad).*s));
m=nnz(mask(h+1-hi(2):h+1-lo(2),lo(1):hi(1)));
end
