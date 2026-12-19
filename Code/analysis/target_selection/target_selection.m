function target_selection
here=fileparts(mfilename('fullpath'));
study=fileparts(fileparts(here));
code=fullfile(study,'competition');addpath(code);
fields=load_fields(fullfile(code,'data'));
cfg=jsondecode(fileread(fullfile(code,'config.json')));
result=readtable(fullfile(study,'results','decision.csv'),'TextType','string');
result=result(result.kind=="grid",:);
theta=(-round(180/cfg.step):(round(180/cfg.step)-1))*cfg.step;
bestUpper=zeros(height(result),1);rivalUpper=bestUpper;peakLoss=bestUpper;
eligible=bestUpper;first=bestUpper;second=bestUpper;cover=false(height(result),1);
c=1;
for pair=1:size(cfg.pairs,1)
 old=cfg.pairs(pair,1);new=cfg.pairs(pair,2);
 for grade=string(cfg.choices(:))'
  main=fields.("main_"+grade);side=fields.("side_"+grade);
  prior=main(:,old);future=main(:,new);
  [~,peakBolt]=max(max(reshape(prior,[],24),[],1));
  mem=[];HH={};FF={};
  for weldName=string(cfg.welds(:))'
   weld=fields.("weld_"+weldName);maxRate=max([max(prior),max(side(:,old)),max(weld(:,old))]);
   for fraction=cfg.x(:)'
    n=fraction/maxRate;
    nonMain=min(1/max(side(:,new)./(1-n*side(:,old))),1/max(weld(:,new)./(1-n*weld(:,old))));
    pos=find(mem==n,1);
    if isempty(pos)
     [retained,fresh]=shank_times(prior,future,n,cfg.step);
     mem(end+1)=n;HH{end+1}=retained;FF{end+1}=fresh;
    else
     retained=HH{pos};fresh=FF{pos};
    end
    for width=cfg.radii(:)'
     assert(result.old(c)==string(cfg.old{old}) && result.future(c)==string(cfg.old{new}) && ...
       result.bolt(c)==grade && result.weld(c)+"_"+result.view(c)==weldName && ...
       abs(result.x(c)-fraction)<1e-12 && result.radius(c)==width,'Unexpected grid key');
     times=retained(:,abs(theta)<=width);
     bounds=gain_bounds(min(times,[],2),max(times,[],2),fresh,nonMain);
     [sorted,idx]=sort(bounds(:,2),'descend');
     bestUpper(c)=sorted(1);rivalUpper(c)=sorted(2);
     first(c)=idx(1);second(c)=idx(2);
     if bestUpper(c)<=1+cfg.tie,first(c)=0;end
     if rivalUpper(c)<=1+cfg.tie,second(c)=0;end
     eligible(c)=sum(bounds(:,2)>cfg.tau+cfg.tie);
     peakLoss(c)=max(bounds([1:peakBolt-1 peakBolt+1:24],2))-1;
     cover(c)=true;c=c+1;
    end
   end
  end
 end
end
assert(all(cover) && max(abs(result.upper-bestUpper))<1e-9)
assert(all(rivalUpper(result.lower>1+cfg.tie)<=1+cfg.tie))
assert(all(rivalUpper>=1-cfg.tie) && all(peakLoss>=rivalUpper-1-cfg.tie))
out=result(:,["old","future","bolt","weld","view","x","radius","lower","upper","peakId"]);
out.bestTarget=first;out.runnerUp=second;out.runnerUpUpper=rivalUpper;
out.minimumWorstLoss=rivalUpper-1;out.priorPeakWorstLoss=peakLoss;out.viableTargets=eligible;
writetable(out,fullfile(here,'target_opportunity.csv'))
for width=[0 45 180]
 rows=out(out.radius==width,:);
 fprintf('Half width %g; per 2520: no target %d, one %d, at least two %d; max loss %.8g\n', ...
 width,sum(rows.viableTargets==0),sum(rows.viableTargets==1),sum(rows.viableTargets>=2),max(rows.minimumWorstLoss));
end
end
