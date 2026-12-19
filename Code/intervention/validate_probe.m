function validate_probe
o=fileparts(mfilename('fullpath'));
v=read_h1_npz(fullfile(o,'pressure_inputs.npz'));
read=@(n)readtable(fullfile(o,[n '.csv']),'TextType','string','VariableNamingRule','preserve');
R=read('probe_summary'); G=read('patch_geometry'); B=read('bolt_inputs');
P=jsondecode(fileread(fullfile(o,'protocol.json')));
W=G.tributary_area_mm2';W=W/sum(W);
d=(v.Hshear5-v.Hshearneg5)/10;
beta=hypot(d(:,1),d(:,2))'; u0=sum(v.Hshear0.*d,2)'./max(1e-14,beta);
H0=v.HenvP(v.Henvq==0,:); F=zeros(size(H0));
for j=find(B.weak_sector=="True")'
    m=G.nearest_main==B.bolt_id(j); delta=B.U_axial_N(j)-B.H_axial_N(j);
    F(m)=delta.*H0(m)/sum(H0(m).*G.tributary_area_mm2(m)');
end
assert(abs(F*G.tributary_area_mm2-1675807.1875)<1e-6);
Z=zeros(2,numel(H0));
for j=1:2
    Z(j,:)=min(.3*H0,max(-.3*H0,u0));
    qq=pathKnots(P.histories(j,:),v.Henvq);
    for q=qq
        lim=.3*press(q,v.Henvq,v.HenvP);
        Z(j,:)=min(lim-beta*q,max(-lim-beta*q,Z(j,:)));
    end
end
rmsArea=@(a)sqrt(sum(W.*a.^2));
Y=nan(height(R),4);
for arm=["H","Rplus","I","ResetR"]
    if arm=="I", X=v.Uenvq; A=v.UenvP; else,X=v.Henvq; A=v.HenvP;end
    if arm=="Rplus" || arm=="ResetR",A=A+F;end
    limit=.3*press(0,X,A);
    post=min(limit,max(-limit,Z));
    if arm=="ResetR",post(:)=0;end
    for k=1:2
        a=P.probes(k,2);
        zz=post; qq=pathKnots(P.probes(k,:),X);
        for cycle=1:P.cycles
            zz0=zz;hi=zz;lo=zz;inc=0;
            abspeak=rmsArea(zz0(1,:)-zz0(2,:));
            for q=qq
                lim=.3*press(q,X,A);
                zz=min(lim-beta*q,max(-lim-beta*q,zz));
                t=zz+beta*q; hi=max(hi,t);lo=min(lo,t);
                inc=max(inc,rmsArea((zz(1,:)-zz0(1,:))-(zz(2,:)-zz0(2,:))));
                abspeak=max(abspeak,rmsArea(zz(1,:)-zz(2,:)));
            end
            range=hi-lo;
            take=R.arm==arm & R.amplitude==a & R.cycle==cycle;
            assert(nnz(take)==1);
            Y(take,:)=[inc abspeak rmsArea(range(1,:)-range(2,:)) rmsArea(zz(1,:)-zz(2,:))];
        end
    end
end
A=[R.peak_increment_rms_MPa,R.peak_absolute_rms_MPa,R.range_contrast_rms_MPa,R.end_gap_rms_MPa];
err=max(abs(Y-A),[],2);assert(max(err)<1e-12);
T=[R(:,{'arm','amplitude','cycle'}),array2table(Y,'VariableNames',{'increment_MPa','absolute_MPa','range_MPa','end_gap_MPa'})];
T.max_error_MPa=err;writetable(T,fullfile(o,'matlab_projection.csv'));
fprintf('MATLAB %s, %d paired comparisons, maximum absolute difference %.13g MPa\n',version,numel(A),max(err));
end
function qq=pathKnots(vertices,X)
qq=[];
for j=2:numel(vertices)
    u=vertices(j-1);v=vertices(j); knots=X(X>min(u,v) & X<max(u,v));
    if u>v,knots=flip(knots);end
    qq=[qq,knots',v];
end
end
function p=press(q,X,A)
k=find(X>=q,1);if k==1,p=A(1,:);return;end
d=(q-X(k-1))/(X(k)-X(k-1)); p=A(k-1,:)+d*(A(k,:)-A(k-1,:));
end
