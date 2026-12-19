function test_core
z=gain_bounds([5;11],[7;18],[30;40],14);assert(abs(z(1,1)-11/7)<1e-12&&z(1,2)==14/5)
z=gain_bounds([5;5],[5;5],[20;20],12);assert(all(z(:,1)==1))
z=gain_bounds([inf;5],[inf;5],[inf;20],4);assert(all(z(:,1)==1))
p=zeros(34560,1);p(1)=0.9;u=zeros(size(p));u(1)=0.1;u(2)=0.2;
[h,f]=shank_times(p,u,1,2.5);assert(abs(h(1,73)-1)<1e-12&&abs(h(1,74)-0.5)<1e-12&&f(1)==5);
assert(all(isinf(h(2:end,:)),'all'))
[e,k]=lower_envelope([0;0;1],[0;-1;-3]);assert(isequal(k,[2;3]) && isequal(e,[0;.5;1]))
[e,k]=lower_envelope([3;1;1],[0;0;0]);assert(isequal(k,2)&&isequal(e,[0;1]))
[e,k]=lower_envelope([1;1.5;2.0000000001],[0;-1;-2]);
assert(isequal(k,[1;2;3]) && e(3)>e(2) && e(3)-e(2)<2e-10)
for g=[1 2 5]
 p=rand(144*g,240);u=rand(144*g,240);
 [h,f]=shank_times(p(:),u(:),.6,2.5);
 for j=1:144
  v=circshift(u,-g*(j-73),1)./(1-.6*p);
  hh=1./max(reshape(v,[],24))';
  assert(isequal(hh,h(:,j)))
  if j==1,[hf,ff]=shank_times(p(:),u(:),.6,2.5/g);assert(isequal(ff,f)),end
  k=mod(g*(j-73)+mod(j,g),144*g);
  target=mod(k+72*g,144*g)+1;
  v=circshift(u,-k,1)./(1-.6*p);
  assert(isequal(1./max(reshape(v,[],24))',hf(:,target)))
 end
end
for trial=1:15
 b=rand(30,1);m=randn(30,1);[edge,ids]=lower_envelope(b,m);
 for ii=1:numel(ids)
  xx=[edge(ii),mean(edge(ii:ii+1)),edge(ii+1)];
  assert(max(abs(b(ids(ii))+m(ids(ii))*xx-min(b+m*xx,[],1)))<1e-12)
 end
end
f=[tempname '.csv']; cleanup=onCleanup(@() delete(f));
s=table(compose('main_%02d',(1:24)'),(1:24)',(101:124)',(201:224)', ...
    'VariableNames',{'bolt_id','U','W45','W225'});
sr=s(24:-1:1,[4 2 1 3]);writetable(sr,f);assert(isequal(read_preloads(f),s{:,2:4}))
sr.bolt_id(1)=sr.bolt_id(2);writetable(sr,f);
failed=false;try,read_preloads(f);catch,failed=true;end;assert(failed)
file=[tempname '.mat'];sigfile=[file '.sha256'];
clearCache=onCleanup(@() cleanup_cache(file,sigfile));
signature="pair=7";T=table(1);A=T;Z=T;wall=1;save(file,'signature','T','A','Z','wall');
fid=fopen(sigfile,'wt');fprintf(fid,'%s',hashfile(file));fclose(fid);
assert(read_pair_cache(file,"pair=7") && ~read_pair_cache(file,"pair=8"))
fid=fopen(file,'ab');fwrite(fid,uint8(1));fclose(fid);assert(~read_pair_cache(file,"pair=7"))
fid=fopen(file,'wb');fwrite(fid,uint8('incomplete'));fclose(fid);
fid=fopen(sigfile,'wt');fprintf(fid,'%s',hashfile(file));fclose(fid);assert(~read_pair_cache(file,"pair=7"))
for i=1:80
 A=rand(4,3)*8+0.01; F=max(A,[],2)+rand(4,1);O=rand*12;
 g=gain_bounds(min(A,[],2),max(A,[],2),F,O);
 [a,b,c,d]=ndgrid(1:3); K=[a(:) b(:) c(:) d(:)];
 X=A((K-1)*4+(1:4));V=min(O,min(X,[],2));
 for j=1:4
  Y=X;Y(:,j)=F(j);r=min(O,min(Y,[],2))./V;
  assert(max(abs([min(r) max(r)]-g(j,1:2)))<1e-11)
 end
end
fprintf('PASS envelope degeneracies, keyed inputs, wrong pair and damaged cache, 80 x 81 x 4 explicit replacement actions.\n')
end
function cleanup_cache(data,receipt)
if isfile(data),delete(data);end
if isfile(receipt),delete(receipt);end
end
