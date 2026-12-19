function [H,F]=shank_times(P,U,n,step)
z=numel(P)/240; m=round(360/step);
assert(z==fix(z) && mod(z,144)==0 && n*max(P)<1 && mod(z,m)==0)
w=z/144;S=reshape(1-n*P,w,[]);U=reshape(U,w,[]);
fu=max(reshape(U,10*z,24),[],1); F=1./fu';
if n==0,H=repmat(F,1,m);return,end
out=zeros(z,24);q=(0:143)';cursor=mod(q+q',144)+1;
idx=reshape(cursor+reshape(144*(0:9),1,1,10),144,[]);
offset=(0:w-1)'+(0:w-1);
for j=1:24
 cols=(j-1)*1440+(1:1440);
 u=U(:,cols);s=S(:,cols);lo=min(s,[],1);
 upper=max(u,[],1);lower=min(u,[],1);
 right=reshape([2:144 1]'+144*(0:9),1,[]);
 upper=max(upper,upper(right));lower=min(lower,lower(right));
 guaranteed=max(fu(j),max(lower(idx)./lo,[],2));
 best=repmat(guaranteed',w,1);
 [r,k]=find(upper(idx)./lo>guaranteed);
 doubleU=reshape([reshape(u,z,10);reshape(u,z,10)],[],1);
 jump=max(1,floor(6e5/w^2));
 for b=1:jump:numel(k)
  use=b:min(numel(k),b+jump-1);i=k(use);h=r(use);
  base=floor((i-1)/144)*2*z+(mod(i-1,144)+h-1)*w+1;
  raw=doubleU(base'+offset(:));
  v=reshape(raw,w,[])./repelem(s(:,i),1,w);
  v=reshape(max(v,[],1),w,[]);
  [groups,~,g]=unique(h);
  val=accumarray(reshape((1:w)'+w*(g'-1),[],1),v(:),[w*numel(groups),1],@max,0);
  best(:,groups)=max(best(:,groups),reshape(val,w,[]));
 end
 out(:,j)=best(:);
end
H=1./circshift(out,z/2,1)';H=H(:,1:(z/m):end);
assert(~any(isnan(H),'all') && all(H<=F*(1+1e-12),'all'))
end
