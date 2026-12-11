function value=readNpzScalar(file,name)
% Read the few scalar metadata fields directly from the NPZ ZIP archive.
archive=java.util.zip.ZipFile(char(file)); cleanup=onCleanup(@() archive.close());
entry=archive.getEntry([char(name) '.npy']); assert(~isempty(entry));
stream=archive.getInputStream(entry); streamCleanup=onCleanup(@() stream.close());
% InputStream.read() is supported by the Java 8 runtime in older MATLAB.
% These scalar metadata entries are small; read() returns unsigned bytes.
nBytes=double(entry.getSize()); assert(nBytes>=0 && nBytes<1000000);
bytes=zeros(1,nBytes,'uint8');
for k=1:nBytes
    byte=stream.read(); assert(byte>=0,'Unexpected end of ZIP entry.');
    bytes(k)=uint8(byte);
end
assert(isequal(bytes(1:6),[147 uint8('NUMPY')]) && bytes(7)==1);
len=double(bytes(9))+256*double(bytes(10)); header=char(bytes(11:10+len));
data=bytes(11+len:end);
dtype=regexp(header,'''descr'':\s*''([^'']+)''','tokens','once'); dtype=dtype{1};
if startsWith(dtype,'<U')
    text=char(typecast(data,'uint32')); value=string(text(text~=0));
elseif strcmp(dtype,'<f8'), value=typecast(data,'double');
elseif strcmp(dtype,'<i4'), value=double(typecast(data,'int32'));
elseif strcmp(dtype,'<i8'), value=double(typecast(data,'int64'));
else, error('Unsupported metadata dtype %s',dtype); end
assert(isscalar(value),'Expected scalar session metadata.');
end
