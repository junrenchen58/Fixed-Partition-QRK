function [errorSquared,maxQuantile] = phase_trial(p,g,t)
%PHASE_TRIAL Pair all block sizes on one system and candidate sequence.
m = p.pairs(g,1);
beta = p.pairs(g,2);
s = RandStream('mrg32k3a','Seed',p.seed);
base = 1000000 + 10000*(g-1) + 32*(t-1);
s.Substream = base+1;

% Store rows as contiguous columns. Generate in batches to limit memory.
At = zeros(p.n,m);
for first = 1:8192:m
    idx = first:min(m,first+8191);
    G = randn(s,p.n,numel(idx));
    At(:,idx) = G./vecnorm(G,2,1);
end
x_star = randn(s,p.n,1);
x_star = x_star/norm(x_star);
K = round(m*beta);
support = randperm(s,m,K);
epsilon = zeros(m,1);
signs = 2*randi(s,2,K,1)-3;
epsilon(support) = signs.*(1+9*rand(s,K,1));
b = At.'*x_star + epsilon;

s.Substream = base+2;
rows = randi(s,m,p.T,1);
errorSquared = zeros(1,numel(p.D));
maxQuantile = zeros(size(errorSquared));
for j = 1:numel(p.D)
    D = p.D(j);
    B = m/D;
    h = ceil(p.q*D);
    s.Substream = base+D+1;
    blocks = reshape(randperm(s,m),D,B);
    s.Substream = base+D+2;
    choices = randi(s,B,p.T,1);

    x = zeros(p.n,1);
    for k = 1:p.T
        i = rows(k);
        I = blocks(:,choices(k));
        ai = At(:,i);
        r = ai.'*x-b(i);
        v = At(:,I).'*x-b(I);
        v(I==i) = r;  % preserve exact ties
        % |r| is at most the h-th order statistic iff fewer than h are smaller.
        if nnz(abs(v)<abs(r)) < h
            x = x-r*ai;
        end
    end
    errorSquared(j) = norm(x-x_star)^2;
    % The terminal test covers every block, including unvisited ones.
    residual = abs(At.'*x-b);
    ordered = sort(reshape(residual(blocks),D,B),1);
    maxQuantile(j) = max(ordered(h,:));
end
end
