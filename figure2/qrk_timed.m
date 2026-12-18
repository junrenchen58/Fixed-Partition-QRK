function [err,seconds,setupSeconds,numAccepted] = qrk_timed(A,b,x_star,rows,cfg,q,stride,family,draws)
%QRK_TIMED Time the QRK iterations separately from one-time block construction.
[m,n] = size(A);
x = zeros(n,1);
T = numel(rows);
D = cfg.D;
B = floor(m/D);
h = ceil(q*D);
fresh = strcmp(cfg.method,'fresh');
useFull = strcmp(cfg.method,'full');

setup = tic;
switch cfg.method
    case 'multisets'
        blocks = randi(family,m,D,B);
    case 'partition'
        % For D=800, omit 400 rows from the blocks only. All m can update x.
        perm = randperm(family,m);
        blocks = reshape(perm(1:B*D),D,B);
    case 'full'
        blocks = (1:m).';
end
if ~fresh && ~useFull
    % Pack fixed rows contiguously. Residuals still use the current iterate.
    blockA = cell(1,B);
    blockB = cell(1,B);
    for j = 1:B
        blockA{j} = A(blocks(:,j),:);
        blockB{j} = b(blocks(:,j));
    end
end
setupSeconds = toc(setup);
err = zeros(T+1,1);
err(1) = norm(x-x_star)^2;
seconds = zeros(T/stride+1,1);
accepted = false(T,1);

% Include quantile draws, projections and error evaluation in each interval.
timer = tic;
for window = 1:T/stride
    if fresh
        samples = randi(draws,m,D,stride);
    elseif ~useFull
        choices = randi(draws,B,1,stride);
    end
    for t = 1:stride
        k = (window-1)*stride+t;
        i = rows(k);
        if useFull
            v = A*x-b;
            r = v(i);
        else
            if fresh
                I = samples(:,t);
                v = A(I,:)*x-b(I);
            else
                j = choices(t);
                I = blocks(:,j);
                v = blockA{j}*x-blockB{j};
            end
            r = A(i,:)*x-b(i);
            v(I==i) = r; % Preserve exact ties for every copy of the candidate.
        end
        % |r| <= the h-th order statistic iff fewer than h entries are smaller.
        if nnz(abs(v)<abs(r)) < h
            x = x-r*A(i,:).';
            accepted(k) = true;
        end
        err(k+1) = norm(x-x_star)^2;
    end
    seconds(window+1) = toc(timer);
end
numAccepted = nnz(accepted);
end
