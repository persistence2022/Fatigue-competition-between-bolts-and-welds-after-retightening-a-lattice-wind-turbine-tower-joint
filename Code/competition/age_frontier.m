function age_frontier(out,D,C)
phi=((-round(180/C.step)):(round(180/C.step)-1))*C.step;P=D.main_W3(:,3);U=D.main_W3(:,1);
Pstar=max(P);P=P/Pstar;z=numel(P)/240;P=reshape(P,z,240);U=reshape(U,z,240);
idx=31:40; J=setdiff(1:240,idx);
F=1/max(U(:,idx),[],'all');
P4=P(:,idx);U4=U(:,idx); G=cell(20*numel(phi),7);nG=0;Z={};T={};L={};guard=0;
for w=string(C.welds(:))'
 W=D.("weld_"+w);S=D.side_W3;
 D0=[S(:,3)/Pstar;W(:,3)/Pstar;max(P(:,J),[],1)';0];
 u=[S(:,1);W(:,1);max(U(:,J),[],1)';1/F];
 code=[2*ones(height(S),1);3*ones(height(W),1);ones(numel(J),1);4];
 assert(all(D0<1)&all(u>0))
 B=1./u;M=-D0./u;
[edge,active]=lower_envelope(B,M);assert(all(ismember(code(active),[2 3])),'A second main shank or a fresh target can censor the target');
 for j=1:numel(active)
  k=active(j); L(end+1,:)={w,edge(j),edge(j+1),code(k),k,B(k),M(k)};
  for x=[edge(j) (edge(j)+edge(j+1))/2 edge(j+1)]
   guard=max(guard,abs((B(k)+M(k)*x)/min(B+M*x)-1));
  end
 end
 for tau=[1 1.05 C.tau 1.25 1.5]
  X=zeros(numel(phi),1);
  for h=1:numel(phi)
   V=circshift(U4,-round(phi(h)*z/360),1);
   onset=NaN;
   for j=1:numel(active)
    k=active(j);lo=edge(j);hi=edge(j+1);v0=V*B(k)/tau;v1=P4+V*M(k)/tau;
    left=v0+lo*v1;right=v0+hi*v1;
    if max(left,[],'all')<=1 && max(right,[],'all')>1
     ok=v1>0 & right>1;cut=min((1-v0(ok))./v1(ok));
     assert(isnan(onset)&&cut>=lo-1e-10&&cut<=hi+1e-10);onset=cut;
    elseif max(left,[],'all')>1
     assert(any((left>1)&(right>1),'all') && isfinite(onset))
    end
   end
   assert(isfinite(onset)&&onset<1&&onset>0)
   K=min(B(active)+M(active)*onset);
   err=abs(max(onset*P4+K*V/tau,[],'all')-1);guard=max(guard,err);
   for sign=[-1 1]
    xx=onset+sign*min(1e-7,(1-onset)/3); Kx=min(B(active)+M(active)*xx);
    assert((min((1-xx*P4)./V,[],'all')<Kx/tau)==(sign==1))
   end
   X(h)=onset;
   nG=nG+1;G(nG,:)={w,tau,phi(h),onset,onset/Pstar,K,err};
  end
  for radius=0:C.centreStep:180
   ix=abs(phi)<=radius;
   Z(end+1,:)={w,tau,radius,min(X(ix)),max(X(ix)),(1-max(X(ix)))/Pstar};
  end
  for r=[0 15 45 90 180]
   ix=abs(phi)<=r;
   T(end+1,:)={w,r,tau,min(X(ix)),max(X(ix)),sum(X(ix)<0.99),sum(ix)};
  end
 end
end
assert(guard<1e-10)
fprintf('Envelope and onset max error %.4g, %d shifts and %d supports\n',guard,height(G),height(Z))
pack(out,'phase_onset',G,'weld tau shift onset blocks cap error')
pack(out,'robust_onset',Z,'weld tau radius possible guaranteed windowBlocks')
pack(out,'target_by_support',T,'weld radius tau possible guaranteed aboveAt99 gridSize')
pack(out,'active_segments',L,'weld left right group row intercept slope')
end
function pack(out,name,x,names)
writetable(cell2table(x,'VariableNames',split(string(names))'),fullfile(out,[name '.csv']))
end
