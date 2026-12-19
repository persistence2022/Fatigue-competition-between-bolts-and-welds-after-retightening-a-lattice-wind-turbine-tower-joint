function [edge,active]=lower_envelope(b,m)
b=b(:);m=m(:);
assert(~isempty(b) && isequal(size(b),size(m)) && all(isfinite([b;m])))
if numel(b)>4e5
 pool=1:numel(b);
 for x=[0 1 .75]
  [~,i]=min(b(pool)+m(pool)*x);
  i=pool(i);v=b(pool);w=v+m(pool);
  pool=pool((v<=b(i)+32*eps(abs(b(i)))) | (w<=b(i)+m(i)+32*eps(abs(b(i))+abs(m(i)))));
 end
 if numel(pool)<numel(b)/2
  [edge,id]=lower_envelope(b(pool),m(pool));active=reshape(pool(id),[],1);return
 end
end
n=numel(b);
ordered=sortrows([-m,b,(1:n)'],[1 2 3]);
ids=ordered(:,3);
ids=ids([true;diff(m(ids))~=0]);
stack=zeros(size(ids));first=zeros(size(ids));top=0;
for j=ids'
    while top>0
        prev=stack(top);
        cross=(b(j)-b(prev))/(m(prev)-m(j));
        if cross>first(top),break,end
        top=top-1;
    end
    if top==0,cross=-Inf;end
    top=top+1;stack(top)=j;first(top)=cross;
end
starts=first(1:top);
ends=[starts(2:end);Inf];
use=starts<1 & ends>0;
active=stack(find(use));
edge=[max(0,starts(use));1];
assert(~isempty(active) && edge(1)==0 && all(diff(edge)>0))
end
