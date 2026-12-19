function B=gain_bounds(L,V,F,O)
bmin=others(L,O);bmax=others(V,O);
B=[min(F,bmin)./min(V,bmin), min(F,bmax)./min(L,bmax),bmin,bmax];
end
function t=others(v,O)
v=v(:);[first,j]=min(v);t=repmat(min(first,O),size(v));
v(j)=Inf;t(j)=min(O,min(v));
end
