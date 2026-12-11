function report = run_domain()
d = fileparts(mfilename('fullpath'));
get = @(f) readtable(fullfile(d,f),'TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
sp = get('my_positive_bins.csv');
assert(height(sp)==1516 && all(sp.count>0))
a = -(sp.source_mean_kNm+sp.source_range_kNm/2)/168.3/200;
b = -(sp.source_mean_kNm-sp.source_range_kNm/2)/168.3/200;
err = max(abs([a-sp.q_min;b-sp.q_max]));
assert(err < 1e-10)
left = min(a); right = max(b);
assert(all(a > -5) && all(b < 5))
s = get('support_by_trajectory.csv');
t = get('support_summary.csv');
assert(height(s)==3*342 && height(t)==24)
for k=1:height(t)
    m = s.variant==t.variant(k);
    if t.dlc(k)~="all", m = m & s.dlc==t.dlc(k); end
    z = s(m,:);
    if t.variant(k)=="lever168p3", arm=168.3; else, arm=168.5; end
    amin = min(-z.My_at_qmin_kNm/(arm*200));
    bmax = max(-z.My_at_qmax_kNm/(arm*200));
    err=max([err abs(t.q_min(k)-amin) abs(t.q_max(k)-bmax)]);
    assert(sum(z.n)==t.n(k) && height(z)==t.records(k))
    assert(sum(z.q_min<=-5)==t.neg5_records(k) && sum(z.q_max>=5)==t.pos5_records(k))
    assert(sum(z.q_min<left)==t.below_spectrum_records(k) && sum(z.q_max>right)==t.above_spectrum_records(k))
    for signal=["pos5","neg5","above_spectrum","below_spectrum"]
        v=z.(signal+"_time_s");
        frac=sum(z.occurrence.*v)/sum(z.occurrence.*z.duration_s);
        err=max(err,abs(frac-t.(signal+"_time_fraction")(k)));
    end
end
assert(err<1e-10)
x = get('concurrent_by_trajectory.csv'); c = get('concurrent_summary.csv');
assert(height(x)==342 && numel(unique(x.key))==342)
ratio=abs(x.Mz_at_abs_My_peak_kNm)./x.abs_Mz_peak_kNm;
lag=abs(x.time_My_peak_s-x.time_Mz_peak_s);
assert(max(abs(ratio-x.concurrent_peak_ratio))<1e-10 && max(abs(lag-x.lag_abs_s))<1e-10)
for k=1:height(c)
    m=(x.dlc==c.dlc(k)) | (c.dlc(k)=="all");
    v=x.(c.metric(k))(m);
    assert(abs(median(v)-c.q50(k))<1e-10 && abs(median(abs(v))-c.abs_median(k))<1e-10)
    qq=interp1(1:numel(v),sort(v),1+(numel(v)-1)*[.1 .25 .75 .9]);
    assert(max(abs(qq-[c.q10(k) c.q25(k) c.q75(k) c.q90(k)]))<1e-9)
end
p = get('preload_source_288.csv'); e = get('preload_difference_192.csv');
assert(height(p)==288 && height(e)==192)
min_side=0; max_residual=0; max_mismatch=0;
for w=[45 225]
    u=sortrows(p(p.layout=="U",:),'bolt_id');
    v=sortrows(p(p.layout=="W"+string(w),:),'bolt_id');
    z=sortrows(e(e.weak_sector_deg==w,:),'bolt_id');
    assert(all(u.bolt_id==v.bolt_id & u.bolt_id==z.bolt_id & u.element==v.element & u.ip==v.ip))
    dc=u.command_N-v.command_N; df=u.SF1_N-v.SF1_N;
    assert(sum(dc==279300)==6 && sum(dc==-93100)==18 && sum(dc==0)==72)
    assert(all(df(dc>0)>0) && all(df(dc<0)<0))
    min_side=max(min_side,max(abs(df(dc==0))));
    max_residual=max(max_residual,max(abs(df-dc)));
    max_mismatch=max([max_mismatch;abs(df-z.delta_SF1_N);abs(dc-z.delta_command_N)]);
end
assert(max_mismatch<1e-8)
report=struct('release',version('-release'),'range',[left right],...
    'support_error_max',err,'n_traj',height(x),'samples',sum(x.n),...
    'median_ratio',median(ratio),'median_abs_lag_s',median(lag),...
    'same_first_peak',sum(lag==0),'median_abs_rho_My_Mz',median(abs(x.rho_My_Mz)),...
    'median_abs_rho_My_Fx',median(abs(x.rho_My_Fx)),...
    'max_side_difference_N',min_side,'max_residual_to_command_N',max_residual,...
    'max_preload_extract_mismatch_N',max_mismatch,...
    'scope','Cross-check of compact numeric extracts only. No repeated FE solve.');
h=fopen(fullfile(d,'domain_matlab.json'),'w','n','UTF-8'); assert(h>=0)
closer=onCleanup(@()fclose(h));
fprintf(h,'%s\n',jsonencode(report,'PrettyPrint',true));
disp(report)
end
