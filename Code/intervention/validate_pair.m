function validate_pair
o=fileparts(mfilename('fullpath'));p=fullfile(o,'kk_pair');
get=@(f) readtable(fullfile(p,[f '.csv']),'TextType','string','VariableNamingRule','preserve');
X=read_h1_npz(fullfile(p,'kkAB_fields.npz'));
Y=read_h1_npz(fullfile(p,'kkBA_fields.npz'));
H=get('kkAB_frames');K=get('kkBA_frames');L=get('paired_probe');S=get('paired_stress');B=get('kkAB_beam_keys');
G=readtable(fullfile(o,'patch_geometry.csv'),'TextType','string','VariableNamingRule','preserve');
assert(all(H.step==K.step) && max(abs(H.time-K.time))<1e-9 && isequal(G.node,X.node_ids,Y.node_ids));
wt=G.tributary_area_mm2/sum(G.tributary_area_mm2);
home=find(H.step=="HIST_03" & H.time==1);assert(isscalar(home));
assert(height(H)-home==16);
key=["main","side","weld"];r=[21.653 12.095];
z=zeros(6,8);idx=0;
for j=1:2
    ids=home+(j-1)*8+(0:8);
    dx=X.contact(ids,:,2:3)-Y.contact(ids,:,2:3);
    ref=dx(1,:,:); shear=sqrt(sum((dx-ref).^2,3)*wt);
    dp=X.contact(ids,:,1)-Y.contact(ids,:,1);
    pressure=sqrt((dp-dp(1,:)).^2*wt);
    a=L(L.cycle==j,:); assert(height(a)==9);
    shearerr=max(abs(shear-a.CSHEAR_increment_rms_MPa));
    presserr=max(abs(pressure-a.CPRESS_increment_rms_MPa));
    for k=1:3
        idx=idx+1;
        if k<3
            use=startsWith(B.bolt_id,key(k));
            u=beamrange(X.beam(ids,use,:),r(k));v=beamrange(Y.beam(ids,use,:),r(k));
        else
            u=weldrange(X.weld(ids,:,:));v=weldrange(Y.weld(ids,:,:));
        end
        t=S(S.group==key(k) & S.cycle==j,:);
        z(idx,:)=[j k numel(u) shearerr presserr abs(max(u,[],'all')-t.peak_range_AB_MPa) abs(max(v,[],'all')-t.peak_range_BA_MPa) abs(max(abs(u-v),[],'all')-t.max_abs_range_difference_MPa)];
    end
end
assert(max(z(:,4:8),[],'all')<1e-9);
T=array2table(z,'VariableNames',{'cycle','group_number','keys','shear_error_MPa','pressure_error_MPa','range_AB_error_MPa','range_BA_error_MPa','range_contrast_error_MPa'});
T.group=key(T.group_number)';writetable(T,fullfile(p,'matlab_pair_check.csv'));
fprintf('MATLAB %s. Maximum absolute error %.15g MPa\n',version,max(z(:,4:8),[],'all'));
end
function y=beamrange(f,r)
t=-180:2.5:177.5;sz=size(f);A=pi*r^2;Z=pi*r^3/4;
n=reshape(f(:,:,1),[],1)/A;c=reshape(-f(:,:,5)-1i*f(:,:,4),[],1)/Z;
v=reshape(n+real(c*exp(1i*deg2rad(t))),sz(1),sz(2),[]);
y=squeeze(max(v,[],1)-min(v,[],1));
end
function y=weldrange(f)
t=-60:2.5:60;sz=size(f);
meanv=reshape((f(:,:,1)+f(:,:,2))/2,[],1);
u=reshape((f(:,:,1)-f(:,:,2))/2-1i*f(:,:,3),[],1);
v=reshape(meanv+real(u*exp(1i*deg2rad(2*t))),sz(1),sz(2),[]);
y=squeeze(max(v,[],1)-min(v,[],1));
end
