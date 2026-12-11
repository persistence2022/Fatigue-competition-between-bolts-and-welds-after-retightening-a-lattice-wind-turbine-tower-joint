function run_mechanism
here=fileparts(mfilename('fullpath'));
base=fileparts(fileparts(here));
oldDir=fullfile(base,'competition','data');
snDir=fullfile(base,'intervention','kk_pair','sn');
C=jsondecode(fileread(fullfile(here,'design.json')));
T=table; K=table; E=table; D=table; names=["target","other_main","side","weld"];
ages=[C.primary_ages(:); C.local_ages(:)];
for bolt=string(C.resistance(:))'
    for weld=string(C.weld(:))'
        channels=["main_"+bolt,"side_"+bolt,"weld_"+weld];
        raw=cell(1,3);
        for j=1:3
            channel=channels(j);
            raw{j}=struct('old',bind(oldDir,channel+".bin",7),'one',bind(snDir,channel+"_damage_f64.bin",5),'replay',bind(snDir,channel+"_stream_f64.bin",7));
        end
        targetIndex=(4321:5760)';assert(size(raw{1}.old,1)==34560);
        indexes={targetIndex,setdiff((1:34560)',targetIndex), ...
            (1:size(raw{2}.old,1))',(1:size(raw{3}.old,1))'};
        for field=string(C.arm(:))'
            groups=cell(1,4);
            for j=1:4
                c=max(j-1,1);keys=indexes{j};src=raw{c};
                if field=="H"
                    count=1;debit=src.one(keys,1);rate=debit;
                elseif field=="R"
                    count=1;debit=src.one(keys,4);rate=src.one(keys,2);
                else
                    count=2;debit=src.replay(keys,2);rate=src.replay(keys,3)-src.replay(keys,2);
                end
                assert(all(rate>=0) && all(debit>=0));
                groups{j}=struct('old',src.old(keys,3),'debit',debit,'rate',rate,'indices',keys);
            end
            for n=ages'
                h=zeros(1,4);wit=zeros(1,4);Pmax=0;gross=0;
                for j=1:4
                    v=groups{j};a=n*v.old;gross=max(gross,max(a));
                    Pmax=max(Pmax,max(a+v.debit));
                    [h(j),loc]=horizon(a,v.debit,v.rate,count);wit(j)=v.indices(loc);
                    K=[K;table(bolt,weld,field,n,names(j),h(j),wit(j),channels(max(j-1,1)), ...
                        a(loc),v.debit(loc),v.rate(loc),'VariableNames', ...
                        {'bolt','weld','arm','n','population','horizon','row','channel','prior_at_row','prefix_at_row','future_at_row'})];
                end
                v=groups{1};
                [fresh,loc]=horizon(zeros(size(v.old)),v.debit,v.rate,count);
                freshRow=v.indices(loc);cap=min(h(2:end));nom=min(h);
                status="eligible";
                if gross>=1,status="prior_exhausted";elseif Pmax>=1,status="prefix_exhausted";end
                required=C.goal_ratio*h(1);
                structural=(status=="eligible" && fresh>required && h(2)>required && isfinite(required));
                ks=NaN;kw=NaN;fraction10=NaN;fractionSat=NaN;action10=NaN;actionSat=NaN;
                target10Row=NaN;targetSatRow=NaN;gain=NaN;
                if status=="eligible" && isfinite(nom) && nom>0
                    gain=min(cap,fresh)/nom;
                    if structural
                        ks=(h(3)-count)/(required-count);kw=(h(4)-count)/(required-count);
                    end
                    if min(cap,fresh)>C.goal_ratio*nom
                        [fraction10,action10,target10Row]=fraction_needed(n,v,count,C.goal_ratio*nom);
                    end
                    if isfinite(cap) && fresh>=cap
                        [fractionSat,actionSat,targetSatRow]=fraction_needed(n,v,count,cap);
                    end
                end
                if n==44528 && bolt=="W3" && field=="R"
                    portion=unique([0:1:40,1e6*fraction10,1e6*fractionSat]);
                    for ppm=portion
                        life=horizon(n*(1-ppm/1e6)*v.old,v.debit,v.rate,count);
                        D=[D;table(weld,n,ppm,life,cap,min(cap,life)/nom, ...
                            'VariableNames',{'weld','n','clear_ppm','target_horizon','competitor_horizon','gain'})];
                    end
                end
                T=[T;table(bolt,weld,field,n,status,count,gross,Pmax,h(1),h(2),h(3),h(4),fresh,freshRow,nom,cap,gain, ...
                    logical(structural),ks,kw,fraction10,action10,target10Row,fractionSat,actionSat,targetSatRow, ...
                    'VariableNames',{'bolt','weld','arm','n','status','prefix_probes','peak_prior','peak_after_prefix', ...
                    'target_keep','other_main','side','weld_horizon','target_clear','target_clear_row','keep_system','non_target_cap','gain', ...
                    'dual_removal_can_qualify','side_rate_fraction','weld_rate_fraction','alpha_goal','alpha_goal_margin','alpha_goal_row', ...
                    'alpha_cap','alpha_cap_margin','alpha_cap_row'})];
                for bits=0:3
                    remain=[true,true,~bitget(bits,1),~bitget(bits,2)];
                    comp=min(h(remain & [false true true true]));keep=min(h(1),comp);after=min(fresh,comp);
                    ratio=NaN;
                    if status=="eligible" && isfinite(keep) && keep>0,ratio=after/keep;end
                    E=[E;table(bolt,weld,field,n,bits,keep,after,ratio,'VariableNames', ...
                        {'bolt','weld','arm','n','excluded_code','retained','cleared','gain'})];
                end
            end
        end
    end
end
writetable(T,fullfile(here,'critical_limits.csv'));
writetable(K,fullfile(here,'population_limits.csv'));
writetable(E,fullfile(here,'exclusion_cases.csv'));
writetable(D,fullfile(here,'clearance_curve.csv'));
fprintf('MATLAB %s. %d configurations, %d population horizons, %d controlled exclusions.\n',version,height(T),height(K),height(E));
end
function A=bind(directory,filename,ncols)
info=dir(fullfile(directory,filename));nr=info.bytes/(8*ncols);assert(mod(nr,1)==0);
fid=fopen(fullfile(directory,filename),'rb','ieee-le');guard=onCleanup(@() fclose(fid));
A=fread(fid,[nr ncols],'double');assert(size(A,2)==ncols && all(isfinite(A),'all') && all(A>=0,'all'));
end
function [h,key]=horizon(P,D,U,b)
z=Inf(size(P));i=U>0;z(i)=b+(1-P(i)-D(i))./U(i);
[h,key]=min(z);
end
function [a,margin,key]=fraction_needed(n,v,b,target)
p=n*v.old;full=v.debit+(target-b)*v.rate;
if any(full(p==0)>1)
    a=NaN; margin=NaN;key=NaN;return
end
d=zeros(size(p));where=p>0;d(where)=(p(where)+full(where)-1)./p(where);
[raw,j]=max(d);a=max(0,raw);key=v.indices(j);margin=a*p(j);
if a==0,key=NaN;margin=0;end
end
