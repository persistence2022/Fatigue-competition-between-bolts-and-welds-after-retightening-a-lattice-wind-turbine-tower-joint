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
D.force=read_preloads(fullfile(base,'preload.csv'));
end
