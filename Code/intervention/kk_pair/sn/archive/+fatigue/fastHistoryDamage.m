function D=fastHistoryDamage(Y,curves,extraStressFactor)
validateattributes(Y,{'double'},{'2d','real','finite','nonempty'});[nt,np]=size(Y);if nargin<3,extraStressFactor=ones(np,1);end
extraStressFactor=extraStressFactor(:);validateattributes(extraStressFactor,{'double'},{'real','finite','positive','vector'});assert(numel(extraStressFactor)==np);
if ~iscell(curves),curves={curves};end
factors=zeros(numel(curves),1);
for k=1:numel(curves),v=fatigue.validateCurve(curves{k});factors(k)=v.stress_factor;assert(strcmp(curves{k}.mean_model,'none')&&strcmp(curves{k}.stress_unit,'MPa')&&strcmp(curves{k}.input_measure,'range'),'fatigue:FastCurve','Batch kernel requires MPa range and no mean correction.');end
D=zeros(np,numel(curves));stack=zeros(nt,np);stack(1,:)=Y(1,:);top=ones(1,np);previous=Y(1,:);direction=zeros(1,np);
for t=2:nt
    changed=Y(t,:)~=previous;newDirection=sign(Y(t,:)-previous);turn=find(changed&direction~=0&newDirection~=direction);
    push(turn,previous(turn));previous(changed)=Y(t,changed);direction(changed)=newDirection(changed);
end
last=find(direction~=0);push(last,previous(last));
for row=1:max(top)-1
    cols=find(top>row);r=abs(stack(sub2ind([nt np],repmat(row+1,size(cols)),cols))-stack(sub2ind([nt np],repmat(row,size(cols)),cols)));accumulate(cols,r,.5*ones(size(cols)));
end
    function push(cols,values)
        if isempty(cols),return;end
        top(cols)=top(cols)+1;stack(sub2ind([nt np],top(cols),cols))=values;
        while true
            eligible=cols(top(cols)>=3);if isempty(eligible),break;end
            ix=sub2ind([nt np],top(eligible),eligible);old=abs(stack(ix-1)-stack(ix-2));recent=abs(stack(ix)-stack(ix-1));close=recent>=old;
            if ~any(close),break;end
            selected=eligible(close);ix=ix(close);ranges=old(close);half=top(selected)==3;count=ones(size(selected));count(half)=.5;accumulate(selected,ranges,count);
            lastValues=stack(ix);middle=stack(ix-1);
            hc=selected(half);stack(sub2ind([nt np],ones(size(hc)),hc))=middle(half);stack(sub2ind([nt np],2*ones(size(hc)),hc))=lastValues(half);top(hc)=2;
            fc=selected(~half);top(fc)=top(fc)-2;stack(sub2ind([nt np],top(fc),fc))=lastValues(~half);
            cols=selected;
        end
    end
    function accumulate(cols,ranges,counts)
        if isempty(cols),return;end
        cols=cols(:);ranges=ranges(:);counts=counts(:);
        for cc=1:numel(curves)
            c=curves{cc};factor=factors(cc);
            r=ranges.*extraStressFactor(cols)*factor;active=r>0&r>=c.cutoff_MPa;assigned=false(size(r));increment=zeros(size(r));
            for ss=1:numel(c.lower_range_MPa)
                selected=active&~assigned&r>=c.lower_range_MPa(ss);increment(selected)=counts(selected)*10^(-c.log10A(ss)).*r(selected).^c.slopes(ss);assigned(selected)=true;
            end
            D(cols,cc)=D(cols,cc)+increment;
        end
    end
end
