function result = snDamage(stress,meanStress,count,curve)
stress=stress(:); meanStress=meanStress(:); count=count(:);
fatigue.validateCurve(curve);
assert(numel(stress)==numel(meanStress) && numel(stress)==numel(count),'fatigue:Dimensions','Cycle dimensions differ.');
validateattributes([stress;meanStress;count],{'double'},{'real','finite'});
assert(all(stress>=0) && all(count>=0),'fatigue:Negative','Ranges/counts cannot be negative.');
assert(isfield(curve,'source_id') && strlength(string(curve.source_id))>0,'fatigue:Source','An explicit S-N source is required.');
switch curve.stress_unit
    case 'MPa', unitScale=1;
    case 'Pa', unitScale=1e-6;
    otherwise, error('fatigue:Unit','Unsupported stress unit.');
end
r=stress*unitScale; mu=meanStress*unitScale;
switch curve.input_measure
    case 'range'
    case 'amplitude', r=2*r;
    otherwise, error('fatigue:Measure','Specify range or amplitude.');
end
switch curve.mean_model
    case 'none'
    case 'goodman_tensile_only'
        validateattributes(curve.fu_MPa,{'double'},{'scalar','positive','finite'});
        assert(all(mu<curve.fu_MPa),'fatigue:MeanLimit','Mean stress reaches Goodman singularity; perform static check.');
        r=r./(1-max(mu,0)/curve.fu_MPa);
    otherwise, error('fatigue:MeanModel','Unspecified mean-stress treatment.');
end
validateattributes([curve.gamma_M curve.gamma_F curve.gamma_n curve.thickness_mm curve.reference_thickness_mm curve.damage_limit],{'double'},{'positive','finite'});
validateattributes(curve.thickness_exponent,{'double'},{'scalar','nonnegative','finite'});
if strcmp(curve.resistance_basis,'characteristic')
    assert(curve.gamma_M==1 && curve.gamma_F==1 && curve.gamma_n==1,'fatigue:Basis','Characteristic runs require unit partial factors.');
elseif ~strcmp(curve.resistance_basis,'design')
    error('fatigue:Basis','Specify characteristic or design resistance.');
end
thicknessFactor=max(curve.thickness_mm/curve.reference_thickness_mm,1)^curve.thickness_exponent;
effectiveRange=r*thicknessFactor*curve.gamma_M*curve.gamma_F*curve.gamma_n;
lower=curve.lower_range_MPa(:); slopes=curve.slopes(:); intercept=curve.log10A(:);
assert(numel(lower)==numel(slopes) && numel(lower)==numel(intercept) && lower(end)==0 && all(diff(lower)<0),'fatigue:Segments','S-N segment lower limits must descend to zero.');
validateattributes([lower;slopes;intercept],{'double'},{'finite'});
assert(all(slopes>0),'fatigue:Slope','Slopes must be positive.');
validateattributes(curve.cutoff_MPa,{'double'},{'scalar','nonnegative','finite'});
N=inf(size(r)); segment=zeros(size(r)); active=effectiveRange>0 & effectiveRange>=curve.cutoff_MPa;
for k=1:numel(lower)
    ix=active & segment==0 & effectiveRange>=lower(k);
    N(ix)=10.^(intercept(k)-slopes(k)*log10(effectiveRange(ix)));
    segment(ix)=k;
end
damage=count./N;
result=struct('damage',sum(damage),'utilization',sum(damage)/curve.damage_limit,...
    'per_cycle_group_damage',damage,'N',N,'effective_range_MPa',effectiveRange,...
    'range_MPa',r,'mean_MPa',mu,'segment',segment,'thickness_factor',thicknessFactor,...
    'resistance_basis',curve.resistance_basis,'source_id',curve.source_id);
end
