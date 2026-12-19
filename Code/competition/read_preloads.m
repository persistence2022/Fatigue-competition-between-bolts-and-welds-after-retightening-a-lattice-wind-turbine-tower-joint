function F=read_preloads(path)
T=readtable(path,'TextType','string','VariableNamingRule','preserve');
vars=["bolt_id","U","W45","W225"];assert(all(ismember(vars,string(T.Properties.VariableNames))))
ids=string(T.bolt_id);wanted=compose('main_%02d',(1:24)');
[found,pos]=ismember(wanted,ids);
assert(height(T)==24 && numel(unique(ids))==24 && all(found),'Invalid main-bolt ID set');
F=T{pos,{'U','W45','W225'}};assert(isnumeric(F)&&all(isfinite(F)&F>0,'all'))
end
