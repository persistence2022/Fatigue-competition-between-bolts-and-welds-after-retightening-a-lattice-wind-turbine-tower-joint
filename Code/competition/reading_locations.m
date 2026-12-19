function B=reading_locations(destination)
base=fileparts(mfilename('fullpath'));
root=fileparts(base);
if nargin==0,destination=fullfile(root,'results','reading_locations.csv');end
D=load_fields(fullfile(base,'data'));
C=jsondecode(fileread(fullfile(base,'config.json')));
reports=readtable(fullfile(root,'results','sensor_budget.csv'),'TextType','string');
pairs=unique(reports(:,{'old','future','x','radius'}),'rows','stable');
grid=-180:C.centreStep:(180-C.centreStep);
L=round(180/C.step);
phi=abs(mod(round(grid(:)/C.step)-(-L:L-1)+L,2*L)-L)*C.step;
M=D.main_W3;S=D.side_W3;W=D.weld_DNV_normal;
th=C.tau+C.tie;
counts=zeros(height(pairs),24);r=zeros(height(pairs),7);
for s=1:height(pairs)
 t=pairs(s,:);
 a=find(string(C.old)==t.old);b=find(string(C.old)==t.future);
 k=reports.old==t.old & reports.future==t.future & reports.x==t.x & reports.radius==t.radius;
 Y=sortrows(reports(k,:),'centre');
 assert(isequal(Y.centre,grid') && numel(unique(Y.target))==1)
 j=Y.target(1);
 n=t.x/max([M(:,a);S(:,a);W(:,a)]);
 O=min([(1-n*S(:,a))./S(:,b);(1-n*W(:,a))./W(:,b)]);
 [H,F]=shank_times(M(:,a),M(:,b),n,C.step);
 unrestricted=min(H,[],2);unrestricted(j)=Inf;
 R=max(H(j,:));
 A=zeros(24,numel(grid));
 for c=1:numel(grid)
  ids=phi(c,:)<=t.radius;
  V=repmat(unrestricted,1,24);
  V(1:25:end)=min(H(:,ids),[],2);
  V(j,:)=Inf;
  T=R*ones(1,24);T(j)=max(H(j,ids));
  cap=min(min(V,[],1),O);
  A(:,c)=(min(F(j),cap)./min(T,cap))';
 end
 assert(all((A(j,:)'>th)==(Y.targetOnly>th)) && all((max(A,[],1)'>th)==(Y.bestOne>th)))
 ok=A>th;v=sum(ok,2);winner=find(v==max(v),1);
 if v(j)==max(v),winner=j;end
 counts(s,:)=v';
 r(s,:)=[j,winner,sum(Y.none>th),v(j),v(winner),sum(any(ok,1)),sum(Y.allKnown>th)];
end
assert(height(pairs)==144 && height(reports)==20736)
B=[pairs,array2table(r,'VariableNames',{'target','chosen','noReading','targetOnly','fixedLocation','reportWise','allReported'}),array2table(counts,'VariableNames',compose("bolt%02d",1:24))];
assert(all(B.noReading<=B.targetOnly & B.targetOnly<=B.fixedLocation & B.fixedLocation<=B.reportWise & B.reportWise<=B.allReported))
writetable(B,destination);
disp(sum(r(:,3:7),1))
end
