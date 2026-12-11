function validate_restoration
o=fileparts(mfilename('fullpath')); p=fullfile(o,'kk_pair');
read=@(n)readtable(fullfile(p,[n '.csv']),'TextType','string','VariableNamingRule','preserve');
S=read('Rplus_stress');G=read('Rplus_field');F=read('Rplus_forces');K=read('kkAB_beam_keys');
X=read_h1_npz(fullfile(p,'kkAB_fields.npz'));Y=read_h1_npz(fullfile(p,'kkRplus_fields.npz'));
T=read('kkRplus_frames');U=read('kkAB_frames');C=read('Rplus_contact_probe');
j=find(T.step=="LOCK"&T.time==1);i=find(U.step=="HIST_03"&U.time==1);
assert(isscalar(i) && isscalar(j));ix=i+(0:8);iy=j+(0:8);
assert(isequal(G.node,X.node_ids,Y.node_ids) && isequal(U.step(ix(2:end)),T.step(iy(2:end))));
assert(max(abs(U.time(ix(2:end))-T.time(iy(2:end))))<1e-8);
[present,ids]=ismember(F.bolt_id+"_"+F.element,K.bolt_id+"_"+K.element);assert(all(present));
Xn=reshape(X.beam(i,ids,1),[],1);Yn=reshape(Y.beam(j,ids,1),[],1);
w=G.tributary_area_mm2/sum(G.tributary_area_mm2);
errN=max(abs([F.H_before_N-Xn;F.lock_N-Yn;F.delta_lock_N-(Yn-Xn)]));assert(errN<1e-6);
dP=Y.contact(iy,:,1)-X.contact(ix,:,1);e=abs(sqrt((dP.^2)*w)-C.pressure_rms_change_MPa);assert(max(e)<1e-9);
cases=["main","selected","retained_main","side","weld","weld_normal"];Z=zeros(6,5);
for k=1:numel(cases)
    group=cases(k);row=S(S.group==group,:);assert(height(row)==1);
    if k<=4
        if k==1, select=startsWith(K.bolt_id,"main");else,select=ismember(K.bolt_id,F.bolt_id(F.group==group));end
        if k==4,r=12.095;else,r=21.653;end
        a=from_beam(X.beam(ix,select,:),r);b=from_beam(Y.beam(iy,select,:),r);
        c=from_beam(cat(1,X.beam(i,select,:),Y.beam(1:j,select,:)),r);
    else
        if k==6,ang=0;else,ang=-60:2.5:60;end
        a=from_weld(X.weld(ix,:,:),ang);b=from_weld(Y.weld(iy,:,:),ang);
        c=from_weld(cat(1,X.weld(i,:,:),Y.weld(1:j,:,:)),ang);
    end
    [m,I]=max(a,[],'all');m2=max(b,[],'all');
    Z(k,:)=[abs(m-row.H_peak_range_MPa),abs(m2-row.R_peak_range_MPa),abs(max(abs(b-a),[],'all')-row.max_abs_fixed_change_MPa),abs(max(c,[],'all')-row.max_operational_range_MPa),abs(b(I)-row.R_at_H_peak_MPa)];
end
assert(max(Z,[],'all')<1e-8);
V=array2table(Z,'VariableNames',{'H_error_MPa','R_error_MPa','change_error_MPa','operation_error_MPa','held_peak_followup_error_MPa'});
V.group=cases';V.force_max_error_N=repmat(errN,6,1);V.pressure_max_error_MPa=repmat(max(e),6,1);writetable(V,fullfile(p,'matlab_Rplus_check.csv'));
fprintf('R+ cross-check MATLAB %s, force %.12g N, pressure %.12g MPa, stress %.12g MPa\n',version,errN,max(e),max(Z,[],'all'));
end
function r=from_beam(B,d)
n=size(B,1);m=size(B,2);a=-180:2.5:177.5;
x=reshape(B(:,:,1),[],1)/(pi*d^2);
v=reshape(-B(:,:,5)-1i*B(:,:,4),[],1)/(pi*d^3/4);
s=reshape(x+real(v*exp(1i*deg2rad(a))),n,m,[]);
r=squeeze(max(s,[],1)-min(s,[],1));
end
function r=from_weld(B,a)
n=size(B,1);m=size(B,2);x=reshape((B(:,:,1)+B(:,:,2))/2,[],1);
v=reshape((B(:,:,1)-B(:,:,2))/2-1i*B(:,:,3),[],1);
s=reshape(x+real(v*exp(1i*deg2rad(2*a))),n,m,[]);
r=squeeze(max(s,[],1)-min(s,[],1));
end
