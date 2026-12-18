function run_figure1()
%RUN_FIGURE1 A single paired realization of original and fixed-partition QRK.
m = 1000;
n = 120;
beta = 0.07;
q = 0.7;
D = 10;
T = 100000;
seed = 3;

% The two methods share the system and the sequence of candidate rows.
[problem, partition, updates, fresh, choices] = RandStream.create( ...
    'mrg32k3a','NumStreams',5,'Seed',seed);
A = randn(problem,m,n);
A = A ./ vecnorm(A,2,2);
x_star = randn(problem,n,1);
x_star = x_star/norm(x_star);
count = floor(beta*m);
support = randperm(problem,m,count).';
epsilon = zeros(m,1);
epsilon(support) = 10*(2*rand(problem,count,1)-1);
b = A*x_star + epsilon;

B = m/D;
h = ceil(q*D);
blocks = reshape(randperm(partition,m),D,B);
rows = randi(updates,m,T,1);
blockIDs = randi(choices,B,T,1);
x1 = zeros(n,1);
x2 = zeros(n,1);
initialError = norm(x1-x_star)^2;
errors = ones(T+1,2);
for k = 1:T
    i = rows(k);
    sample = randi(fresh,m,D,1);
    x1 = qrkStep(A,b,x1,i,sample,h);
    x2 = qrkStep(A,b,x2,i,blocks(:,blockIDs(k)),h);
    errors(k+1,1) = norm(x1-x_star)^2/initialError;
    errors(k+1,2) = norm(x2-x_star)^2/initialError;
end

% Convert the relative errors to the squared errors shown in the figure.
errors = errors*initialError;
iterations = (0:T).';
out = fullfile(fileparts(mfilename('fullpath')),'output');
if ~isfolder(out), mkdir(out); end
save(fullfile(out,'results.mat'),'iterations','errors','seed');
plotErrors(iterations,errors,fullfile(out,'figure1.pdf'));
end

function x = qrkStep(A,b,x,i,S,h)
% Compute all dot products identically to preserve ties when i occurs in S.
rows = [S; i];
r = sum(A(rows,:).*x.',2) - b(rows);
ordered = sort(abs(r(1:end-1)));
if abs(r(end)) <= ordered(h)
    x = x - r(end)*A(i,:).';
end
end

function plotErrors(k,e,file)
% Exact zeros, if any, are replaced only for logarithmic display.
e(e==0) = max(realmin,min(e(e>0))/10);
lo = floor(log10(min(e(:)))-0.6);
hi = ceil(log10(max(e(:)))+0.6);
fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.9 4.7]);
if isprop(fig,'Theme'), fig.Theme = 'light'; end
ax = axes(fig);
curves = semilogy(ax,k,e,'-','LineWidth',1.7);
curves(1).Color = [0.835 0.369 0];
curves(2).Color = [0 0.4 0.67];
set(ax,'Color','w','XColor',[.13 .14 .16],'YColor',[.13 .14 .16], ...
    'TickLabelInterpreter','latex','FontSize',13,'Box','on','LineWidth',0.75, ...
    'TickDir','out','YMinorTick','off','XGrid','on','YGrid','on', ...
    'YMinorGrid','off','GridColor',[.38 .42 .47],'GridAlpha',.17, ...
    'XLim',[0 k(end)],'YLim',[10^lo 10^hi],'YTick',10.^(-30:5:0));
ax.XAxis.Exponent = 0;
xticks(ax,0:20000:k(end));
xticklabels(ax,{'$0$','$20\,000$','$40\,000$','$60\,000$','$80\,000$','$100\,000$'});
xlabel(ax,'Iteration $k$','Interpreter','latex','FontSize',16);
ylabel(ax,'$\|\mathbf{x}_k-\mathbf{x}^{\star}\|_2^2$','Interpreter','latex','FontSize',16);
lg = legend(ax,curves,{'Original QRK (Algorithm 1)','Our New QRK (Algorithm 2)'}, ...
    'Interpreter','latex','FontSize',13,'Location','northoutside', ...
    'Orientation','horizontal','Box','off');
lg.ItemTokenSize = [26 12];
exportgraphics(fig,file,'ContentType','vector','BackgroundColor','white', ...
    'Units','points','Padding',6);
close(fig);
end
