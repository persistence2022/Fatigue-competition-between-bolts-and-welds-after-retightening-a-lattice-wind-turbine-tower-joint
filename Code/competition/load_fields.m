function D=load_fields(base)
M=readtable(fullfile(base,'binary.csv'),'TextType','string');
assert(ismember('key_sha256',M.Properties.VariableNames),'Key digests are required for all rate matrices')
required=["main_EC3","main_F1","main_W3","side_EC3","side_F1","side_W3", ...
    "weld_DNV_sector","weld_DNV_normal","weld_IIW_sector","weld_IIW_normal"];
assert(height(M)==numel(required) && all(ismember(required,M.channel)) && all(M.cols==7));
for k=1:height(M)
 assert(strcmpi(hashfile(fullfile(base,M.channel(k)+".keys.gz")),M.key_sha256(k)),'Material key checksum mismatch')
 f=fullfile(base,M.channel(k)+".bin");
 assert(strcmpi(hashfile(f),M.sha256(k)),'Binary checksum mismatch')
 fid=fopen(f,'rb','ieee-le');a=fread(fid,[M.rows(k),inf],'double');fclose(fid);
 assert(isequal(size(a),[M.rows(k) 7]) && all(isfinite(a)&a>=0,'all'))
 D.(M.channel(k))=a;
end
rates=fullfile(fileparts(fileparts(base)),'rates');
A=fullfile(rates,'angular.csv'); assert(isfile(A));
fields=readtable(A,'TextType','string'); assert(height(fields)==70);
D.sig=string(hashfile(A));
for channel=required
 rows=fields(fields.channel==channel,:);
 assert(isequal(rows.field,["U";"W45";"W225";"L0";"L1";"H0";"H1"]) && all(rows.stride==rows.stride(1)))
 stride=rows.stride(1); n=rows.angles(1); sampled=1:stride:n;
 assert(numel(sampled)==round((n-1)/stride)+1 || mod(n,stride)==0)
 a=zeros(numel(sampled)*rows.sections(1),7);
 for idx=1:7
  f=fullfile(rates,rows.file(idx));assert(strcmpi(hashfile(f),rows.sha256(idx)))
  fid=fopen(f,'rb','ieee-le');assert(fid>0);q=fread(fid,[n,inf],'double');fclose(fid);
  assert(size(q,2)==rows.sections(idx) && all(isfinite(q)&q>=0,'all'))
  a(:,idx)=reshape(q(sampled,:),[],1);
 end
 D.(channel)=a;
end
D.force=read_preloads(fullfile(base,'preload.csv'));
end
