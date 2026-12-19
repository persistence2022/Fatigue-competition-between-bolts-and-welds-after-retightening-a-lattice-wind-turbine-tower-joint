function [hit,cand]=read_pair_cache(target,signature)
hit=false;cand=struct();receipt=[target '.sha256'];
if ~isfile(target)||~isfile(receipt),return,end
try
 if ~strcmpi(strtrim(fileread(receipt)),hashfile(target)),return,end
 cand=load(target,'signature','T','A','Z','wall');
 hit=isequal(cand.signature,signature) && all(isfield(cand,{'T','A','Z','wall'}));
catch
 hit=false;
end
end
