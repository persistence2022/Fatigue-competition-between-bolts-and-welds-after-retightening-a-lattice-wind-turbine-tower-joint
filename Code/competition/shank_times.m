function [H,F]=shank_times(P,U,n,step)
z=round(360/step);m=size(P,1)/z;
assert(m==240 && n*max(P)<1)
spare=reshape(1-n*P,z,m);U=reshape(U,z,m);
F=1./reshape(max(reshape(U,z*10,24),[],1),24,1);
ind=mod((0:z-1)'+(-z/2:z/2-1),z)+1;
H=zeros(24,z);
for k=1:z
 v=reshape(U(ind(:,k),:)./spare,z*10,24);
 H(:,k)=1./max(v,[],1)';
end
assert(~any(isnan(H),'all') && all(H<=F*(1+1e-12),'all'))
end
