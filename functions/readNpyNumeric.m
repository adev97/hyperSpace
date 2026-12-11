function [values,nValues]=readNpyNumeric(file,indices)
% Numeric NPY reader. Sparse indices are zero-based flat C-order offsets.
fid=fopen(file,'r','ieee-le'); assert(fid>=0,'Cannot read %s',file);
closer=onCleanup(@() fclose(fid));
magic=fread(fid,6,'*uint8')'; assert(isequal(magic,[147 uint8('NUMPY')]));
version=fread(fid,2,'*uint8');
if version(1)==1, len=fread(fid,1,'uint16');
elseif version(1)==2, len=fread(fid,1,'uint32');
else, error('Unsupported NPY version'); end
header=char(fread(fid,len,'*uint8')'); start=ftell(fid);
shape=regexp(header,'''shape'':\s*\(([^)]*)\)','tokens','once');
dims=sscanf(strrep(shape{1},',',' '),'%d'); nValues=prod(dims);
dtype=regexp(header,'''descr'':\s*''([^'']+)''','tokens','once'); dtype=dtype{1};
assert(ismember(dtype(1),'<|'),'Expected little-endian NPY data.');
switch dtype(2:end)
    case 'f8', precision='double'; width=8;
    case 'f4', precision='single'; width=4;
    case 'i8', precision='int64'; width=8;
    case 'i4', precision='int32'; width=4;
    case 'u8', precision='uint64'; width=8;
    case 'u4', precision='uint32'; width=4;
    case 'u1', precision='uint8'; width=1;
    case 'i1', precision='int8'; width=1;
    otherwise, error('Unsupported dtype %s',dtype);
end
if nargin<2
    values=fread(fid,nValues,[precision '=>double']); assert(numel(values)==nValues);
else
    assert(all(indices>=0 & indices<nValues & mod(indices,1)==0));
    values=zeros(numel(indices),1);
    for k=1:numel(indices)
        assert(fseek(fid,start+width*indices(k),'bof')==0);
        v=fread(fid,1,[precision '=>double']); assert(isscalar(v)); values(k)=v;
    end
end
end