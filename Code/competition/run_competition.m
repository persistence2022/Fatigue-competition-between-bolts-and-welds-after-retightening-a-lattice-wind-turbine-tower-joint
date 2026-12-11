function run_competition(mode)
if nargin==0,mode="full";end
s=fileparts(fileparts(mfilename('fullpath')));base=fullfile(s,'competition');mode=string(mode);
if mode=="module",run_study('test');return,end
if mode=="pilot",run_study('pilot',false);return,end
if mode=="figures",run_study('figures');extras(s);return,end
assert(ismember(mode,["full","analysis"]));out=fullfile(s,'results');
C=jsondecode(fileread(fullfile(base,'config.json')));rng(C.seed,'twister');
D=load_fields(fullfile(base,'data'));
for action=["age_frontier","measurement"]
 if ~isfolder(out),mkdir(out);end
 deps=[action+".m","shank_times.m","gain_bounds.m","config.json","data/binary.csv","load_fields.m","read_preloads.m","hashfile.m","run_competition.m"];
 if action=="age_frontier",deps(end+1)="lower_envelope.m";names=["phase_onset","robust_onset","active_segments","target_by_support"];else,names="sensor_budget";end
 sig=string(version)+"|"+computer;for f=deps,sig=sig+"|"+hashfile(fullfile(base,f));end
 rec=fullfile(out,action+"_receipt.mat");ok=false;
 if isfile(rec)
  try
   old=load(rec);ok=isequal(old.sig,sig) && numel(old.hashes)==numel(names);
   for k=1:numel(names)
    ff=fullfile(out,names(k)+".csv");ok=ok&&isfile(ff)&&old.hashes(k)==string(hashfile(ff));
   end
  catch
   ok=false;
  end
 end
 fprintf('%s cache hit %d\n',action,ok);
 if ~ok
  timer=tic;feval(action,out,D,C);elapsed=toc(timer);hashes=strings(size(names));
  for k=1:numel(names),hashes(k)=hashfile(fullfile(out,names(k)+".csv"));end
  tmpname=[tempname(out) '.mat'];save(tmpname,'sig','elapsed','hashes');movefile(tmpname,rec,'f')
 end
end
run_study('full',mode=="full");
if mode=="full",extras(s);end
end
function extras(s)
addpath(fullfile(s,'intervention'),fullfile(s,'loading'));
plot_domain;plot_probe;plot_pair;
end
