function validation=validateCurve(curve)
assert(isstruct(curve)&&isscalar(curve),'fatigue:Curve','One explicit curve is required.');
required={'source_id','stress_unit','input_measure','resistance_basis','gamma_M','gamma_F','gamma_n',...
    'thickness_mm','reference_thickness_mm','thickness_exponent','lower_range_MPa','slopes','log10A',...
    'cutoff_MPa','mean_model','damage_limit'};
assert(all(isfield(curve,required)),'fatigue:CurveFields','Incomplete S-N contract.');
assert(isscalar(string(curve.source_id))&&strlength(string(curve.source_id))>0,'fatigue:Source','An explicit S-N source is required.');
assert(any(strcmp(curve.stress_unit,{'MPa','Pa'})),'fatigue:Unit','Unsupported stress unit.');
assert(any(strcmp(curve.input_measure,{'range','amplitude'})),'fatigue:Measure','Specify range or amplitude.');
assert(any(strcmp(curve.mean_model,{'none','goodman_tensile_only'})),'fatigue:MeanModel','Unspecified mean-stress treatment.');
positive={'gamma_M','gamma_F','gamma_n','thickness_mm','reference_thickness_mm','damage_limit'};
for k=1:numel(positive),validateattributes(curve.(positive{k}),{'double'},{'scalar','real','positive','finite'});end
validateattributes(curve.thickness_exponent,{'double'},{'scalar','real','nonnegative','finite'});
validateattributes(curve.cutoff_MPa,{'double'},{'scalar','real','nonnegative','finite'});
if strcmp(curve.resistance_basis,'characteristic')
    assert(curve.gamma_M==1&&curve.gamma_F==1&&curve.gamma_n==1,'fatigue:Basis','Characteristic runs require unit partial factors.');
else
    assert(strcmp(curve.resistance_basis,'design'),'fatigue:Basis','Specify characteristic or design resistance.');
end
if strcmp(curve.mean_model,'goodman_tensile_only')
    assert(isfield(curve,'fu_MPa'),'fatigue:MeanLimit','Goodman requires an explicit strength.');
    validateattributes(curve.fu_MPa,{'double'},{'scalar','real','positive','finite'});
end
lower=curve.lower_range_MPa(:);m=curve.slopes(:);a=curve.log10A(:);
validateattributes(lower,{'double'},{'vector','real','finite','nonnegative','nonempty'});
validateattributes(m,{'double'},{'vector','real','finite','positive','nonempty'});
validateattributes(a,{'double'},{'vector','real','finite','nonempty'});
assert(numel(lower)==numel(m)&&numel(lower)==numel(a)&&lower(end)==0&&all(diff(lower)<0),...
    'fatigue:Segments','S-N segment lower limits must descend to zero.');
factor=max(1,curve.thickness_mm/curve.reference_thickness_mm)^curve.thickness_exponent*curve.gamma_M*curve.gamma_F*curve.gamma_n;
assert(isfinite(factor)&&factor>0,'fatigue:Factor','Combined stress factor must be finite and positive.');
validation=struct('stress_factor',factor,'source_id',curve.source_id,'resistance_basis',curve.resistance_basis);
end
