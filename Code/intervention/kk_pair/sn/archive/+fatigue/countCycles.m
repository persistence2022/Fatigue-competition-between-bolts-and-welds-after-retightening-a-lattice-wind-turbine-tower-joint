function cycles = countCycles(signal,time,engine)
if nargin<2 || isempty(time), time=(1:numel(signal))'; end
if nargin<3, engine='internal'; end
x=signal(:); t=time(:);
validateattributes(x,{'double'},{'real','finite','vector'});
validateattributes(t,{'double'},{'real','finite','vector'});
assert(numel(x)==numel(t) && all(diff(t)>0),'fatigue:Time','Time must be increasing and match signal.');
if numel(x)<2 || all(x==x(1)), cycles=zeros(0,5); return; end
if strcmp(engine,'matlab')
    assert(exist('rainflow','file')==2,'fatigue:Toolbox','MATLAB rainflow is unavailable.');
    cycles=rainflow(x,t); return
end
assert(strcmp(engine,'internal'),'fatigue:Engine','Unknown counting engine.');
keep=[true;diff(x)~=0]; x=x(keep); t=t(keep);
turn=[true;diff(x(1:end-1)).*diff(x(2:end))<0;true];
x=x(turn); t=t(turn); stack=zeros(numel(x),2); top=0; cycles=zeros(0,5);
for k=1:numel(x)
    top=top+1; stack(top,:)=[x(k),t(k)];
    while top>=3
        oldRange=abs(stack(top-1,1)-stack(top-2,1));
        newRange=abs(stack(top,1)-stack(top-1,1));
        if newRange<oldRange, break; end
        meanValue=mean(stack(top-2:top-1,1));
        if top==3
            cycles(end+1,:)=[.5,oldRange,meanValue,stack(1,2),stack(2,2)];
            stack(1:2,:)=stack(2:3,:); top=2;
        else
            cycles(end+1,:)=[1,oldRange,meanValue,stack(top-2,2),stack(top-1,2)];
            stack(top-2,:)=stack(top,:); top=top-2;
        end
    end
end
for k=1:top-1
    cycles(end+1,:)=[.5,abs(stack(k+1,1)-stack(k,1)),mean(stack(k:k+1,1)),stack(k,2),stack(k+1,2)];
end
cycles=cycles(cycles(:,2)>0,:);
end
