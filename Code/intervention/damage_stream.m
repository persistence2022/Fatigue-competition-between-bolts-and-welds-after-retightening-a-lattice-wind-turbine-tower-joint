function damage_stream
o=fileparts(mfilename('fullpath'));p=fullfile(o,'kk_pair');s=fullfile(p,'sn');
addpath(fullfile(s,'archive'));cur=jsondecode(fileread(fullfile(s,'curves.json')));
X=read_h1_npz(fullfile(p,'kkAB_fields.npz'));Y=read_h1_npz(fullfile(p,'kkRplus_fields.npz'));
tab=@(n) readtable(fullfile(p,[n '.csv']),'TextType','string','VariableNamingRule','preserve');
F=tab('kkAB_frames');J=tab('kkRplus_frames');B=tab('kkAB_beam_keys');
W=readtable(fullfile(s,'weld_stations.csv'),'TextType','string');assert(isequal(tab('kkAB_weld_keys').hotspot,W.hotspot));
i=find(F.step=="HIST_03"&F.time==1);j=find(J.step=="LOCK"&J.time==1);assert(i==16&&j==5);
hs=i:i+8;rs=j:j+8;
meta={};ver=[];recent={};
for pop=["main","side","weld_DNV_normal","weld_DNV_sector"]
    if ismember(pop,["main","side"])
        labels=pop+["_EC3","_F1","_W3"];cc=cell(1,3);
        for k=1:3,cc{k}=cur.(labels(k));end
        use=startsWith(B.bolt_id,pop);if pop=="main",rad=21.653;else,rad=12.095;end
        h=stress(X.beam(hs,use,:),rad);r=stress(Y.beam(rs,use,:),rad);
        ar=stress(cat(1,X.beam(i,use,:),Y.beam(1:j,use,:)),rad);
        h2=stress(X.beam(i:i+16,use,:),rad);th=ones(size(h,2),1);
    else
        labels=pop;cc={cur.weld};if endsWith(pop,'normal'),a=0;else,a=-60:2.5:60;end
        rad=0;h=weld(X.weld(hs,:,:),a);r=weld(Y.weld(rs,:,:),a);
        ar=weld(cat(1,X.weld(i,:,:),Y.weld(1:j,:,:)),a);
        h2=weld(X.weld(i:i+16,:,:),a);th=repelem(max(1,W.thickness_mm/25).^0.2,length(a));
    end
    assert(max(abs(ar(end,:)-r(1,:)))==0);
    first=[ar;r(2:end,:)];second=[first;r];third=[second;r];fourth=[third;r];
    records={first,second,third,fourth,h,[h;h],h2};
    D=cell(size(records));
    for u=1:numel(records)
        tr=records{u};D{u}=fatigue.fastHistoryDamage(tr,cc,th);
        assert(all(D{u}>=0,'all')&&all(isfinite(D{u}),'all'));
        for k=1:numel(cc)
            [~,idx]=max(D{u}(:,k)); ix=unique([1 idx round(size(tr,2)/2) size(tr,2)]);
            for l=ix
                z=fatigue.countCycles(tr(:,l),[],'internal');q=0;
                if ~isempty(z),c=cc{k};q0=fatigue.snDamage(z(:,2)*th(l),z(:,3),z(:,1),c);q=q0.damage;end
                err=abs(q-D{u}(l,k));assert(err<=max(1e-24,1e-10*D{u}(l,k)));
                ver(end+1,:)=[u l k q D{u}(l,k) err];
            end
        end
    end

    hinc=cell(1,2);
    for count=3:4
        hinc{count-2}=fatigue.fastHistoryDamage(repmat(h,count,1),cc,th);
    end
    for k=1:numel(labels)
        v2=D{6}(:,k)-D{5}(:,k);
        v3=hinc{1}(:,k)-D{6}(:,k);
        v4=hinc{2}(:,k)-hinc{1}(:,k);
        assert(all(isfinite([v2;v3;v4])) && min([v2;v3;v4])>=0)
        d23=max(abs(v2-v3));
        d34=max(abs(v3-v4));
        recent(end+1,:)={char(labels(k)),length(v2),max(v2),max(v3),max(v4),d23,d34};
        fprintf('held %s %d %.16g %.16g %.16g\n',char(labels(k)),length(v2),max(v3),d23,d34)
    end
    for k=1:numel(labels)
        chan=labels(k);fid=fopen(fullfile(s,chan+"_old_to_native_i32.bin"),'rb','ieee-le');ix=fread(fid,inf,'int32')+1;fclose(fid);
        assert(numel(ix)==size(h,2)&&isequal(sort(ix),(1:length(ix))'));
        out=zeros(length(ix),numel(records));
        for u=1:numel(records),out(:,u)=D{u}(ix,k);end
        fid=fopen(fullfile(s,chan+"_stream_f64.bin"),'wb','ieee-le');fwrite(fid,out,'double');fclose(fid);
        d2=out(:,2)-out(:,1);d3=out(:,3)-out(:,2);d4=out(:,4)-out(:,3);
        scale=max(1e-30,max(d3));assert(all(d3>=-1e-22) && max(abs(d3-d4))<=max(1e-19,1e-8*scale));
        diffH=out(:,7)-out(:,6);
        meta(end+1,:)={char(chan),numel(ix),max(d2),max(d3),max(abs(d2-d3)),max(abs(d4-d3)),max(abs(diffH))};
    end
end
writetable(cell2table(recent,'VariableNames',{'channel','points','increment_2_peak','increment_3_peak','increment_4_peak','max_difference_23','max_difference_34'}),fullfile(s,'held_increments.csv'));
T=cell2table(meta,'VariableNames',{'channel','keys','delta_two_peak','delta_three_peak','max_abs_delta_two_minus_three','max_abs_delta_four_minus_three','max_abs_H_actual_two_minus_replay_two'});writetable(T,fullfile(s,'stream_summary.csv'));disp(T);
writetable(array2table(ver,'VariableNames',{'record','native_point','curve_in_group','scalar','batched','absolute_error'}),fullfile(s,'stream_kernel_check.csv'));
fprintf('MATLAB %s. Checked %d kernel cases\\n',version,height(ver));
end
function y=stress(B,d)
a=(-180:2.5:177.5); A=pi*d*d;Z=pi*d^3/4;
v=B(:,:,1)/A + B(:,:,4).*reshape(sind(a),1,1,[])/Z-B(:,:,5).*reshape(cosd(a),1,1,[])/Z;
y=reshape(permute(v,[1 3 2]),size(B,1),[]);
end
function y=weld(F,a)
c=reshape(cosd(a),1,1,[]);s=reshape(sind(a),1,1,[]);
v=F(:,:,1).*c.^2+F(:,:,2).*s.^2+2*F(:,:,3).*s.*c;
y=reshape(permute(v,[1 3 2]),size(F,1),[]);
end
