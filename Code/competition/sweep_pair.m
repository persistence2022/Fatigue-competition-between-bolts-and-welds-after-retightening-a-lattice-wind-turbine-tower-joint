function [T,A,Z]=sweep_pair(D,C,k,pilot)
a=C.pairs(k,1); b=C.pairs(k,2); phi=((-round(180/C.step)):(round(180/C.step)-1))*C.step; iz=find(phi==0);
X=C.x(:)';types=string(C.choices);wdefs=string(C.welds);
if pilot,types="W3";X=[0 .98 .999];end
rr=C.radii(:)'; nr=numel(rr); J=(1:24)';
R=cell(0,44);Y=cell(0,16);Q=cell(0,11);nQ=0;if a==3 && b==1,Q=cell(24*numel(phi),11);end
for ib=1:numel(types)
 t=types(ib); main=D.("main_"+t);side=D.("side_"+t);
 P=main(:,a); U=main(:,b); po=max(reshape(P,[],24))'; [~,rankP]=max(po);
 rankF=0;if a<=3,[~,rankF]=min(D.force(:,a));end
 exposureKeys=[];Hsaved={};Fsaved={};
 for iw=1:numel(wdefs)
  w=wdefs(iw);weld=D.("weld_"+w);pmax=max([max(P),max(side(:,a)),max(weld(:,a))]);
  vals=X;
  if a==3 && b==1 && t=="W3",vals=[vals C.exampleN(:)'*pmax];end
  for x=vals
   nn=x/pmax;S=1/max(side(:,b)./(1-nn*side(:,a)));W=1/max(weld(:,b)./(1-nn*weld(:,a)));
   O=min(S,W);cached=find(exposureKeys==nn,1);
   if isempty(cached)
    [H,F]=shank_times(P,U,nn,C.step);
    exposureKeys(end+1)=nn;Hsaved{end+1}=H;Fsaved{end+1}=F;
   else
    H=Hsaved{cached};F=Fsaved{cached};
   end
   main0=min(H(:,iz));keep=min(main0,O);cap=min(min(F),O);
   base=gain_bounds(H(:,iz),H(:,iz),F,O);[g0,id0]=max(base(:,1));nom=id0;
   if g0<=1+C.tie,nom=0;end
   [~,hot]=min(H(:,iz)); freshMain=min(F); times=[main0 S W]; caps=[freshMain S W];
   [~,source]=min(times);[~,post]=min(caps);
   firstMask=sum([1 2 4].*(abs(times-keep)<=C.rtol*keep));
   capGroupMask=sum([1 2 4].*(abs(caps-cap)<=C.rtol*cap));
   synth=F.*(1-nn*po);synthetic=gain_bounds(synth,synth,F,O);
   [pg,pid]=max(synthetic(:,1)); if pg<=1+C.tie,pid=0;end
   noAct=(1-x)/pmax;
   fullLower=min(H,[],2);omn=gain_bounds(fullLower,max(H,[],2),F,O);
   rawOther=gain_bounds(fullLower,max(H,[],2),F,Inf);
   [ss,ii]=sort(H,1); selected=ii(1,:);common=ones(size(H));
   common(sub2ind(size(H),selected,1:numel(phi)))=min([F(selected)';ss(2,:);O*ones(size(phi))])./min(O,ss(1,:));
   for r=rr
    idx=abs(phi)<=r;h=H(:,idx);l=min(h,[],2);v=max(h,[],2);
    z=gain_bounds(l,v,F,O);[low,id]=max(z(:,1));[up,target]=max(z(:,2));
    if low<=1+C.tie,id=0;end
    if up<=1+C.tie,target=0;end
    jt=target;if jt==0,jt=hot;end
    B=omn(jt,3);one=min(F(jt),B)/min(v(jt),B);ratioOther=rawOther(jt,3)/O;
    rest=min(F(jt),z(jt,3))/min(max(H(jt,:)),z(jt,3));
    f0=NaN;f1=NaN;if rankF>0,f0=base(rankF,1);f1=z(rankF,1);end
    bias=g0-low;crit=(low-C.tau)/(low+C.tau);op=1-C.tau/low;
    status=double(low>C.tau+C.tie)-double(up<=C.tau+C.tie);
    if any(abs(C.exampleN(:)-nn)<1e-6)&&a==3&&b==1&&t=="W3",kind="absolute";else,kind="grid";end
    R(end+1,:)={string(C.old{a}),string(C.old{b}),t,extractBefore(w,"_"),extractAfter(w,"_"),x,nn,r,kind,keep,cap,S,W,main0,source,post,g0,nom,low,id,up,target,status,max(min(common(:,idx),[],2)),base(rankP,1),z(rankP,1),rankP,f0,f1,rankF,pg,pid,z(jt,1),one,rest,omn(jt,1),ratioOther,crit,op,bias,B/O,freshMain,firstMask,capGroupMask};
    if r==0 || r==45 || r==180
     Y(end+1,:)={k,t,w,x,r,jt,one,z(jt,1),ratioOther,z(jt,3),F(jt),O,rankP,rankF,low,B/O};
    end
    assert(low<=up+1e-8&&low>=1-C.tie&&min(common(jt,idx))>=z(jt,1)-1e-9);
   end
   if a==3&&b==1&&t=="W3"&&(kind=="absolute"||any(abs(x-C.profiles(:))<1e-10))
    for h=1:numel(phi)
     z=H(:,iz);z(4)=H(4,h);rem=min(min(z(J~=4)),O);lim=min(rem,F(4));
     nQ=nQ+1;Q(nQ,:)={nn,w,x,phi(h),z(4),S,W,rem,lim,min(z(4),rem),lim/min(z(4),rem)};
    end
   end
  end
 end
end
T=cell2table(R,'VariableNames',split("old future bolt weld view x n radius kind keep0 cap0 side toe main0 first hub g0 id0 lower id upper idUp status coupled peak0 peakFloor peakId force0 forceFloor forceId separated sepId allKnown onlyTarget onlyOthers noneKnown ratioOther epsCritical extraBudget optimism cappedRatioOther freshMain0 firstMask capGroupMask")');
A=cell2table(Y,'VariableNames',split("pair bolt weld x radius tested onlyTarget allKnown ratioOther remaining fresh nonmain peakId forceId bestFloor cappedRatioOther")');
Z=cell2table(Q(1:nQ,:),'VariableNames',split("n weld x phi main04 side toe remaining after before gain")');
end
