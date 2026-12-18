function run_figure2()
%RUN_FIGURE2 Compare squared errors by iteration and by elapsed time.
m = 10000;
n = 100;
beta = 0.125;
q = 0.5;
T = 30000;
numTrials = 40;
stride = 100;
seed = 20261217;
configs = struct('method',{'fresh','multisets','partition','partition','partition','full'}, ...
                 'D',{8,8,8,80,800,m});
C = numel(configs);

data.configs = configs;
data.iterations = (0:T).';
data.checkpoints = (0:stride:T).';
data.errors = zeros(T+1,numTrials,C);
data.seconds = zeros(T/stride+1,numTrials,C);
data.setupSeconds = zeros(numTrials,C);
data.numAccepted = zeros(numTrials,C);
data.executionOrder = zeros(numTrials,C);

% Trial zero warms up all six methods on separate random substreams.
for trial = 0:numTrials
    s = stream(seed,trial,1);
    A = randn(s,m,n);
    A = A./vecnorm(A,2,2);
    x_star = randn(s,n,1);
    x_star = x_star/norm(x_star);
    count = floor(beta*m);
    support = randperm(s,m,count);
    epsilon = zeros(m,1);
    epsilon(support) = 10*(2*rand(s,count,1)-1);
    b = A*x_star + epsilon;

    if trial==0
        steps = 500;
        order = 1:C;
    else
        steps = T;
        order = randperm(stream(seed,trial,3),C);
        data.executionOrder(trial,:) = order;
    end
    % All methods use the same candidate rows. Run serially in random order.
    rows = randi(stream(seed,trial,2),m,steps,1);
    for c = order
        family = stream(seed,trial,2*c+2);
        draws = stream(seed,trial,2*c+3);
        [e,time,setup,accepted] = qrk_timed(A,b,x_star,rows,configs(c),q,stride,family,draws);
        if trial>0
            data.errors(:,trial,c) = e;
            data.seconds(:,trial,c) = time;
            data.setupSeconds(trial,c) = setup;
            data.numAccepted(trial,c) = accepted;
        end
    end
    if trial>0 && mod(trial,10)==0
        fprintf('Figure 2: %d/%d paired trials complete.\n',trial,numTrials);
    end
end

% Aggregate across trials at the same iteration for both axes of panel (b).
data.medianError = squeeze(median(data.errors,2));
data.medianSeconds = squeeze(median(data.seconds,2));
out = fullfile(fileparts(mfilename('fullpath')),'output');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'results.mat'),'data','-v7','-nocompression');
plot_figure2(data,fullfile(out,'figure2.pdf'));
end

function s = stream(seed,trial,id)
% Distinct streams for the problem, shared candidates, order and method draws.
s = RandStream('mrg32k3a','Seed',seed);
s.Substream = 16*trial + id;
end
