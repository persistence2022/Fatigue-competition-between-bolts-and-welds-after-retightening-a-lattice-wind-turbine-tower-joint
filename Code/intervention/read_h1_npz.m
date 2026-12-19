function S = read_h1_npz(path)
tmp=tempname; mkdir(tmp);
files=unzip(path,tmp);
cleanup=onCleanup(@() discardTemp(files,tmp));
S=struct;
for k=1:numel(files)
    [~,field,ext]=fileparts(files{k}); assert(strcmp(ext,'.npy'));
    field=strrep(field,'-','neg');
    file=fopen(files{k},'r','ieee-le'); assert(file>0);
    closeFile=onCleanup(@() fclose(file));
    magic=fread(file,6,'*uint8')';assert(magic(1)==147 && strcmp(char(magic(2:6)),'NUMPY'));
    version=fread(file,2,'*uint8');
    if version(1)==1, bytes=fread(file,1,'uint16'); else, bytes=fread(file,1,'uint32');end
    h=char(fread(file,bytes,'*uint8')');
    dims=regexp(h,"'shape': \(([^)]*)\)",'tokens','once');
    n=str2double(regexp(string(dims{1}),'\d+','match'));
    if numel(n)==1,n=[n 1];end
    if contains(h,"'<f8'"), typ='double';
    elseif contains(h,"'<i8'"),typ='int64';
    elseif contains(h,"'<i4'"),typ='int32';
    else,error('Unexpected NPY data type in %s',field);end
    v=fread(file,inf,typ);assert(numel(v)==prod(n));
    if contains(h,"'fortran_order': False")
        S.(field)=permute(reshape(v,fliplr(n)),numel(n):-1:1);
    else
        S.(field)=reshape(v,n);
    end
    clear closeFile
end
end
function discardTemp(files,tmp)
for i=1:numel(files)
    [folder,~,ext]=fileparts(files{i});
    assert(strcmp(folder,tmp)&&strcmp(ext,'.npy'));
    delete(files{i});
end
rmdir(tmp);
end
