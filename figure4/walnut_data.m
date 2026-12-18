function [A,w] = walnut_data()
% Measured walnut CT data, Hämäläinen et al. (2015), doi:10.5281/zenodo.1254206.
folder = fullfile(fileparts(mfilename('fullpath')),'data');
if ~isfolder(folder), mkdir(folder); end
scan = walnutFile(folder,'Data82.mat','A','m');
fbp = walnutFile(folder,'GroundTruthReconstruction.mat','FBP1200');
A_raw = scan.A;
M = scan.m;                         % 82 detectors by 120 views
[m,n] = size(A_raw);
assert(issparse(A_raw) && m==9840 && n==6724 && isequal(size(M),[82 120]));

% Calibrate the 28-by-28 block averages of the FBP image for evaluation.
U = squeeze(mean(reshape(double(fbp.FBP1200),28,82,28,82),[1 3]));
w.calibration = [A_raw*U(:), A_raw*ones(n,1)] \ M(:);
w.Xref = U*w.calibration(1) + w.calibration(2);

% Apply persistent offsets to the measured sinogram before normalizing.
w.c = diff(prctile(M(:),[5 95]));
M([30 60],:) = M([30 60],:) + w.c;
norms = full(sqrt(sum(A_raw.^2,2)));
S = spdiags(1./norms,0,m,m);
A = S*A_raw;
w.b = S*M(:);
end

function d = walnutFile(folder,name,varargin)
file = fullfile(folder,name);
if isfile(file)
    d = load(file,varargin{:});
    return
end
url = ['https://zenodo.org/records/1254206/files/' name '?download=1'];
tmp = [tempname(folder) '.mat'];
try
    websave(tmp,url,weboptions('Timeout',180));
    d = load(tmp,varargin{:});
    movefile(tmp,file);
catch err
    if isfile(tmp), delete(tmp); end
    error('Could not fetch %s (%s). Download it from %s into %s.', ...
        name,err.message,url,folder);
end
end
