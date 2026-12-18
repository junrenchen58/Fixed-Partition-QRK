function run_figure4()
% Figure 4. Walnut CT with two faulty detector channels.
q = 0.8;
D = 20;
T = 200000;
stride = 100;
seeds = 314159201:314159220;
R = numel(seeds);

[A,w] = walnut_data();
m = size(A,1);
At = A.';
B = m/D;
h = ceil(q*[D D m]);
% Build A*A' in batches for the full-quantile residual updates.
G = zeros(m);
for k = 1:256:m
    cols = k:min(k+255,m);
    G(:,cols) = full(A*At(:,cols));
end

data.w = w;
data.q = q;
data.D = [D D m];
data.seeds = seeds;
data.iterations = (0:stride:T).';
data.errors = zeros(numel(data.iterations),3,R);
data.images = zeros(82,82,3,R);
data.rows = zeros(T,R,'uint16');
data.accepted = false(T,3,R);
for t = 1:R
    % Pair the update rows and use independent substreams for the quantiles.
    s = RandStream('mrg32k3a','Seed',seeds(t));
    s.Substream = 1;
    rows = randi(s,m,T,1);
    data.rows(:,t) = rows;
    for j = 1:3
        switch j
            case 1   % Fresh samples with replacement
                s.Substream = 201;
                I = randi(s,m,D,T);
            case 2   % One fixed partition per repetition
                s.Substream = 202;
                blocks = reshape(randperm(s,m),D,B);
                s.Substream = 203;
                I = blocks(:,randi(s,B,1,T));
            case 3   % Single block of all measurements
                I = [];
        end
        [steps,accepted] = project(A,At,G,w.b,rows,I,h(j));
        data.accepted(:,j,t) = accepted;

        % Replay the projections for scoring, keeping the reference out of QRK.
        x = zeros(size(A,2),1);
        ref = w.Xref(:);
        denom = norm(ref)^2;
        E = ones(numel(data.iterations),1);
        for k = 1:T
            if accepted(k), x = x-steps(k)*At(:,rows(k)); end
            if mod(k,stride)==0
                E(1+k/stride) = norm(x-ref)^2/denom;
            end
        end
        data.errors(:,j,t) = E;
        data.images(:,:,j,t) = reshape(x,82,82);
    end
    if mod(t,5)==0, fprintf('Completed %d of %d paired trials.\n',t,R); end
end
data.medianError = median(data.errors,3);
out = fullfile(fileparts(mfilename('fullpath')),'output');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'results.mat'),'data');
plot_figure4(data,fullfile(out,'figure4.pdf'));
end

function [steps,accepted] = project(A,At,G,b,rows,I,h)
% Accept exactly when fewer than h residual magnitudes are strictly smaller.
x = zeros(size(A,2),1);
steps = zeros(size(rows));
accepted = false(size(rows));
useFull = isempty(I);
if useFull, v = -b; end
guard = 1e-11;
for k = 1:numel(rows)
    i = rows(k);
    a = At(:,i);
    r = a.'*x-b(i);
    if useFull
        % Use rank bounds to detect roundoff ambiguity. Resolve it with
        % direct residuals and the exact, inclusive order statistic.
        u = abs(v);
        if nnz(u<abs(r)-guard)>=h
            take = false;
        elseif nnz(u<abs(r)+guard)<h
            take = true;
        else
            v = A*x-b;
            v(i) = r;
            take = nnz(abs(v)<abs(r))<h;
        end
    else
        J = I(:,k);
        z = At(:,J).'*x-b(J);
        z(J==i) = r;                 % Preserve ties with the candidate.
        take = nnz(abs(z)<abs(r))<h;
    end
    if take
        x = x-r*a;
        accepted(k) = true;
        steps(k) = r;
        if useFull, v = v-r*G(:,i); end
    end
    if useFull && mod(k,256)==0
        v = A*x-b;
    end
end
end
