function measurement(out,D,C)
phase=-round(180/C.step):(round(180/C.step)-1);phi=phase*C.step;B={};S={};
for k=[7 9 10 11 12 13]
 a=C.pairs(k,1);b=C.pairs(k,2);
 t="W3"; M=D.main_W3;side=D.side_W3;weld=D.weld_DNV_normal;
 pp=max([M(:,a);side(:,a);weld(:,a)]);
 for x=[.75 .9 .95 .97 .98 .99 .995 .999]
  n=x/pp; O=min(1/max(side(:,b)./(1-n*side(:,a))),1/max(weld(:,b)./(1-n*weld(:,a))));
  [H,F]=shank_times(M(:,a),M(:,b),n,C.step);
  lo=min(H,[],2);hi=max(H,[],2);
  [~,peak]=max(max(reshape(M(:,a),[],24))');
  q=gain_bounds(lo,hi,F,O);[g,j]=max(q(:,2));if g<=1+C.tie,j=peak;end
  J=(1:24)';other=J~=j;
  for r=[0 15 45]
   for centre=-180:C.centreStep:180-C.centreStep
    selected=abs(mod(phase-round(centre/C.step)+numel(phase)/2,numel(phase))-numel(phase)/2)<=round(r/C.step);
    l=min(H(:,selected),[],2);h=max(H(:,selected),[],2);
    m=inf;bestOne=0;targetOnly=0;who=0;allG=0;none=0;
    for flag=0:1
     hh=hi(j);if flag,hh=h(j);end
     demand=(C.tau+C.tie)*hh;
     needed=other & lo<=demand;
     if min(F(j),O)>demand && all(l(needed)>demand)
      m=min(m,flag+sum(needed));
     end
    end
    unreported=lo;unreported(j)=Inf;
    [first,i]=min(unreported);unreported(i)=Inf;
    c=min(O,first);none=min(F(j),c)/min(hi(j),c);
    targetOnly=min(F(j),c)/min(h(j),c);
    candidateG=repmat(none,25,1);candidateG(j+1)=targetOnly;
    measuredCap=min([O;l(i);unreported]);
    candidateG(i+1)=min(F(j),measuredCap)/min(hi(j),measuredCap);
    [bestOne,who]=max(candidateG);who=who-1;
    c=min([O;l(other)]);allG=min(F(j),c)/min(h(j),c);
    assert((allG>C.tau+C.tie)==isfinite(m)&&((bestOne>C.tau+C.tie)==(m<=1)));
    if isinf(m),m=-1;end
    B(end+1,:)={string(C.old{a}),string(C.old{b}),x,r,centre,j,none,targetOnly,bestOne,who,allG,m};
   end
  end
 end
end
B=cell2table(B,'VariableNames',split("old future x radius centre target none targetOnly bestOne oneId allKnown minSensors")');
writetable(B,fullfile(out,'sensor_budget.csv'));
fprintf('Measurement set challenge, %d reports. Exact test versus singletons passed.\n',height(B))
end
