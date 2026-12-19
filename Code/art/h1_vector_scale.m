function h1_vector_scale(f,pos,limits,map,scale,titletext)
a=axes(f,'Units','centimeters','Position',pos,'FontName','Times New Roman', ...
    'FontSize',9,'XLim',[0 1],'YLim',limits,'XTick',[],'YAxisLocation','right', ...
    'TickDir','out','Box','on','LineWidth',.8,'YScale',scale,'Layer','top','Color','w');
a.Toolbar.Visible='off';hold(a,'on');
if strcmp(scale,'log')
    edges=logspace(log10(limits(1)),log10(limits(2)),size(map,1)+1);
    ex=ceil(log10(limits(1))):floor(log10(limits(2)));
    n=max(1,ceil(numel(ex)/5)); ex=ex(end:-n:1); ex=sort(ex); yticks(a,10.^ex);
else
    edges=linspace(limits(1),limits(2),size(map,1)+1);
end
for j=1:size(map,1)
    patch(a,[0 1 1 0],[edges(j) edges(j) edges(j+1) edges(j+1)],map(j,:), ...
        'EdgeColor','none','HandleVisibility','off');
end
ylabel(a,titletext,'FontSize',9,'FontName','Times New Roman');
a.Position=pos;
end
