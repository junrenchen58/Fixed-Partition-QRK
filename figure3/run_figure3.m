function run_figure3(part)
%RUN_FIGURE3 Estimate the success probability of fixed-partition QRK.
p.n = 100;
p.q = 0.5;
p.T = 60000;
p.numTrials = 100;
p.D = 2:2:16;
p.mGrid = [1680 6720 26880 107520 430080];
p.betaGrid = [0.025 0.05 0.075 0.10 0.125 0.15];
p.fixedM = 26880;
p.fixedBeta = 0.10;
p.errorTol = 1e-10;
p.quantileTol = 1e-5;
p.seed = 20261217;

% The panels share the experiment at (m,beta) = (26880,0.10).
[p.pairs,~,index] = unique([p.mGrid(:) repmat(p.fixedBeta,numel(p.mGrid),1); ...
    repmat(p.fixedM,numel(p.betaGrid),1) p.betaGrid(:)],'rows','stable');
p.panelA = index(1:numel(p.mGrid));
p.panelB = index(numel(p.mGrid)+1:end);

out = fullfile(fileparts(mfilename('fullpath')),'output');
if ~isfolder(out), mkdir(out); end
% Each part has disjoint trials. Separate sessions can compute them in parallel.
if nargin
    validateattributes(part,{'numeric'},{'scalar','integer','>=',1,'<=',4});
    simulatePart(p,part,out);
    return
end
sz = [p.numTrials size(p.pairs,1) numel(p.D)];
data.params = p;
data.errorSquared = zeros(sz);
data.maxQuantile = zeros(sz);
for w = 1:4
    file = fullfile(out,sprintf('part%d.mat',w));
    if ~isfile(file), simulatePart(p,w,out); end
    a = load(file);
    assert(isequal(a.p,p),'Parameters changed. Start with an empty output folder.');
    data.errorSquared(w:4:end,:,:) = a.errorSquared;
    data.maxQuantile(w:4:end,:,:) = a.maxQuantile;
end

data.success = data.errorSquared<=p.errorTol & data.maxQuantile<=p.quantileTol;
data.pSuccess = squeeze(mean(data.success,1));
data.empD50 = empiricalBoundary(p.D,data.pSuccess);
[data.pBad,data.lambda,data.pPred,data.predD50] = phase_prediction( ...
    p.pairs(:,1),p.pairs(:,2),p.D);
save(fullfile(out,'results.mat'),'data');
plot_figure3(data,fullfile(out,'figure3.pdf'));
end

function simulatePart(p,w,out)
ids = w:4:p.numTrials;
groups = size(p.pairs,1);
errorSquared = zeros(numel(ids),groups,numel(p.D));
maxQuantile = zeros(size(errorSquared));
% Stagger the largest systems when running concurrent sessions.
order = circshift(1:groups,2*(w-1));
for j = 1:groups
    g = order(j);
    for t = 1:numel(ids)
        [errorSquared(t,g,:),maxQuantile(t,g,:)] = phase_trial(p,g,ids(t));
    end
    fprintf('Part %d/4, group %d/%d complete (m = %d, beta = %.3f).\n', ...
        w,j,groups,p.pairs(g,1),p.pairs(g,2));
end
save(fullfile(out,sprintf('part%d.mat',w)),'p','errorSquared','maxQuantile');
end

function d50 = empiricalBoundary(D,probability)
% Interpolate the first upward crossing on the raw grid.
d50 = NaN(size(probability,1),1);
for g = 1:size(probability,1)
    y = probability(g,:);
    j = find(y>=0.5,1);
    if isempty(j), continue; end
    if y(j)==0.5
        d50(g) = D(j);
    elseif j>1
        weight = (0.5-y(j-1))/(y(j)-y(j-1));
        d50(g) = D(j-1)+weight*(D(j)-D(j-1));
    end
end
end
