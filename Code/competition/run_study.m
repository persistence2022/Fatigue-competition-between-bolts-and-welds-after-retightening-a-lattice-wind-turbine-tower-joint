function run_study(mode,makeFigures)
if nargin==0,mode="full";end
if nargin<2,makeFigures=true;end
mode=string(mode);assert(ismember(mode,["test","pilot","full","figures","allfigures"]))
base=fileparts(mfilename('fullpath')); s=fileparts(base);
d=fullfile(base,'data');out=fullfile(s,'results');fig=fullfile(s,'figures');
if mode=="pilot",out=fullfile(base,'pilot');fig=out;end
if ~isfolder(out),mkdir(out);end
if ~isfolder(fig),mkdir(fig);end
C=jsondecode(fileread(fullfile(base,'config.json')));rng(C.seed,'twister')
fprintf('MATLAB %s, %s, seed %d, %s\n',version,computer,C.seed,mode);
if mode=="test",test_core;return;end
D=load_fields(d);
if mode=="figures"||mode=="allfigures"
 plot_study(out,fig,D,C,false)
 if mode=="allfigures"
  addpath(fullfile(s,'intervention'),fullfile(s,'loading'));plot_domain;plot_probe;
 end
 return
end
pilot=mode=="pilot";tic0=tic;
test_core; keys=["config.json","sweep_pair.m","read_pair_cache.m","gain_bounds.m","shank_times.m","load_fields.m","read_preloads.m","run_study.m","hashfile.m","test_core.m","data/binary.csv","data/preload.csv","data/source.csv"];
sig=version+"|"+computer+"|"+mode;
for k=1:numel(keys),sig=sig+"|"+hashfile(fullfile(base,keys(k)));end
cache=fullfile(out,'cache');if ~isfolder(cache),mkdir(cache);end
pairs=1:height(C.pairs);if pilot,pairs=7;end
TC={};AC={};ZC={};cost=[];
for k=pairs
 timer=tic;target=fullfile(cache,sprintf('pair_%02d.mat',k));
 receipt=[target '.sha256'];signature=sig+"|pair="+k;hit=false;
 [hit,cand]=read_pair_cache(target,signature);
 if hit
  T=cand.T;A=cand.A;Z=cand.Z;wall=cand.wall;
 else
  [T,A,Z]=sweep_pair(D,C,k,pilot);wall=toc(timer);
  tmp=[tempname(cache) '.mat'];save(tmp,'signature','T','A','Z','wall','-v7');
  tmpHash=[tempname(cache) '.txt'];fid=fopen(tmpHash,'wt');assert(fid>=0);
  fprintf(fid,'%s\n',hashfile(tmp));fclose(fid);
  movefile(tmp,target,'f');movefile(tmpHash,receipt,'f')
 end
 TC{end+1}=T;AC{end+1}=A;if ~isempty(Z),ZC{end+1}=Z;end
 cost=[cost;k,hit,wall,toc(timer)];
 fprintf('Pair %02d | %d rows | cached %d | %.3f s\n',k,height(T),hit,cost(end,4));
end
T=vertcat(TC{:});A=vertcat(AC{:});Z=vertcat(ZC{:});
assert(all(isfinite(T.lower)) && all(T.lower>=1-C.tie) && all(T.upper>=T.lower-C.tie));
assert(all(T.onlyTarget<=T.allKnown+1e-9));ok=T.ratioOther>=1;assert(max(abs(T.onlyTarget(ok)-T.allKnown(ok)))<1e-9)
writetable(T,fullfile(out,'decision.csv'));writetable(A,fullfile(out,'information.csv'));writetable(Z,fullfile(out,'profiles.csv'));
writetable(array2table(cost,'VariableNames',{'pair','cache_hit','first_seconds','elapsed_s'}),fullfile(out,'runtime.csv'))
if ~pilot,assert(height(T)==20224 && height(Z)==3456);end
extra_analysis(out,D,C,pilot);
if makeFigures,plot_study(out,fig,D,C,pilot);end
fprintf('Completed %d decisions in %.3f s including export.\n',height(T),toc(tic0));
end
