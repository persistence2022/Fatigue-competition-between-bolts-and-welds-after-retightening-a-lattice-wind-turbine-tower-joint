function extra_analysis(out,D,C,pilot)
phi=((-round(180/C.step)):(round(180/C.step)-1))*C.step;ix=find(phi==0);X=C.exampleN(:)';
if pilot,X=X(1);end
M=D.main_W3;S=D.side_W3;Z={};T={};E={};V={};L={};Q={};
P=M(:,3);U=M(:,1);z=numel(P)/240;is4=(30*z+1):(40*z);
for n=X
 [H,F]=shank_times(P,U,n,C.step);
 for w=string(C.welds(:))'
  W=D.("weld_"+w);sec=1/max(S(:,1)./(1-n*S(:,3)));toe=1/max(W(:,1)./(1-n*W(:,3)));
  O=min(sec,toe); other=[1:3 5:24];cap=min([min(H(other,:),[],'all'),F(4),O]);
  keep=min([H(:,ix);O]); Xend=min([F(4);H(other,ix);O]);
  hist=n*P;hist(is4)=0;
  for tau=[1 1.05 C.tau 1.25]
   hm=1-max(hist+tau*keep*U);hs=1-max(n*S(:,3)+tau*keep*S(:,1));hw=1-max(n*W(:,3)+tau*keep*W(:,1));
   best=min([hm hs hw]);assert((best>1e-12)==(Xend/keep>tau+1e-12))
   E(end+1,:)={n,w,tau,keep,Xend,Xend/keep,hm,hs,hw,best};
  end
  A=reshape(P(is4),z,10);B=reshape(U(is4),z,10);
  for m=1:round(C.centreStep/C.step):numel(phi)
   field=n*A+cap/C.tau*circshift(B,-round(phi(m)*z/360),1);
   [h,e]=max(field,[],'all');[ii,jj]=ind2sub(size(A),e);
   v=cap/min(cap,H(4,m));assert((h>1+1e-12)==(v>C.tau+1e-12))
   V(end+1,:)={n,w,phi(m),cap,h,v,30+jj,-180+(ii-1)*360/z};
  end
  for stride=round(C.centreStep/C.step)*[1 2 4 6 12]
   for j=0:round(C.centreStep/C.step):(stride-1)
    use=mod(round(phi/C.step)-j,stride)==0;
    gains=cap./min(cap,H(4,use));
    Z(end+1,:)={n,w,stride*C.step,j*C.step,mean(gains>C.tau+C.tie),max(gains),min(gains)};
   end
  end
  for i=1:73
   idx=abs(phi)<=(i-1)*C.centreStep;G=gain_bounds(min(H(:,idx),[],2),max(H(:,idx),[],2),F,O);
   g=G(4,1);
   for eps=C.epsilon(:)'
    ratio=g*(1-eps)/(1+eps); T(end+1,:)={n,w,(i-1)*C.centreStep,eps,g,ratio,1-C.tau/ratio};
   end
  end
  for r=C.radii(:)'
   idx=abs(phi)<=r;lo=min(H(:,idx),[],2);hi=max(H(:,idx),[],2);
   for limit=[O sec toe inf]
    g=gain_bounds(lo,hi,F,limit);Q{end+1}=g(4,1);
   end
   L(end+1,:)={n,w,r,Q{end-3:end}};
  end
 end
end
pack(out,'threshold',E,'n weld tau keep reset gain mainSlack sideSlack toeSlack uniformSlack');
pack(out,'overlap',V,'n weld phi competing overlap gain element materialAngle');
pack(out,'resolution',Z,'n weld step offset aboveShare best worst');
pack(out,'uncertainty',T,'n weld radius eps raw stressRatio relativeSlack');
pack(out,'ablation',L,'n weld radius complete omitToe omitSide mainOnly');
point=(-180+(0:z-1)*360/z)';keys=(39*z+1):(40*z);
writetable(table(point,P(keys),U(keys),'VariableNames',{'phi','prior','future'}),fullfile(out,'section40.csv'))
end
function pack(out,name,x,names)
writetable(cell2table(x,'VariableNames',split(string(names))'),fullfile(out,[name '.csv']))
end
