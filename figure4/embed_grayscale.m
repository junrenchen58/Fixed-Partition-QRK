function embed_grayscale(file,X,limits)
%EMBED_GRAYSCALE Preserve the native pixel values in MATLAB's vector PDF.
% R2026b uses JPEG for images. Replace only those four streams, retaining
% all object offsets and vector graphics. Keep the standard export if a
% different MATLAB writer uses another layout.
fid = fopen(file,'rb');
assert(fid>=0);
b = fread(fid,inf,'*uint8').';
fclose(fid);
s = char(b);
expr = '(?s)(\d+) 0 obj\s*<<\s*/Type /XObject\s*/Subtype /Image\s.*?endstream\s*endobj';
[lo,hi,ids] = regexp(s,expr,'start','end','tokens');
% Read each image's horizontal placement. Do not assume object order.
tiles = regexp(s,['/Matrix\s*\[\s*[\d.-]+\s+0\s+0\s+[-\d.]+\s+([-\d.]+)\s+' ...
    '[-\d.]+\s*\]\s*/Resources\s*<<\s*/XObject\s*<<\s*/Im\d+\s+(\d+)\s+0 R'],'tokens');
if numel(lo)~=4 || numel(tiles)~=4, return; end
[~,order] = sort(cellfun(@(a)str2double(a{1}),tiles));
for j = 1:4
    id = tiles{order(j)}{2};
    ix = find(cellfun(@(a)strcmp(a{1},id),ids));
    if ~isscalar(ix) || ~contains(s(lo(ix):hi(ix)),'/DCTDecode'), return; end
    % One common gray(256) scale, with 8 x 8 identical samples per pixel.
    shades = uint8(floor(256*(X(:,:,j)-limits(1))/diff(limits)));
    encoded = grayStream(repelem(shades,8,8),fileparts(file));
    head = sprintf(['%s 0 obj\n<< /Type /XObject /Subtype /Image\n' ...
        '/Width 656 /Height 656 /BitsPerComponent 8 /ColorSpace /DeviceGray\n' ...
        '/Interpolate false /Filter /FlateDecode\n' ...
        '/DecodeParms << /Predictor 15 /Colors 1 /BitsPerComponent 8 /Columns 656 >>\n' ...
        '/Length %d >>\nstream\n'],id,numel(encoded));
    obj = [uint8(head) encoded uint8(sprintf('\nendstream\nendobj\n'))];
    if numel(obj)>hi(ix)-lo(ix)+1, return; end
    b(lo(ix):hi(ix)) = uint8(' ');
    b(lo(ix)+(0:numel(obj)-1)) = obj;
end
fid = fopen(file,'wb');
assert(fid>=0);
written = fwrite(fid,b,'uint8');
status = fclose(fid);
assert(written==numel(b) && status==0);
end

function encoded = grayStream(pixels,root)
% PNG IDAT streams carry the PDF FlateDecode filter with PNG prediction.
tmp = [tempname(root) '.png'];
imwrite(pixels,tmp,'png','InterlaceType','none');
cleanup = onCleanup(@() delete(tmp));
fid = fopen(tmp,'rb','ieee-be');
assert(fid>=0);
closeFile = onCleanup(@() fclose(fid));
fseek(fid,8,'bof');
encoded = uint8([]);
while true
    n = fread(fid,1,'uint32');
    tag = char(fread(fid,4,'uint8').');
    assert(~isempty(n) && numel(tag)==4);
    if strcmp(tag,'IDAT')
        encoded = [encoded fread(fid,n,'*uint8').']; %#ok<AGROW>
    elseif strcmp(tag,'IEND')
        break
    else
        fseek(fid,n,'cof');
    end
    fseek(fid,4,'cof'); % skip the PNG chunk CRC
end
assert(~isempty(encoded));
clear closeFile cleanup
end
