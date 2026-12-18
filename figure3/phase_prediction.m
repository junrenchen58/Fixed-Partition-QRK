function [pBad,lambda,pPred,d50] = phase_prediction(m,beta,D)
%PHASE_PREDICTION Hypergeometric block probabilities and Poisson prediction.
% Rows index (m,beta) pairs and columns index the even block sizes.
m = double(m(:));
beta = double(beta(:));
D = double(D(:).');
if isscalar(m), m = repmat(m,size(beta)); end
if isscalar(beta), beta = repmat(beta,size(m)); end
K = round(m.*beta);

% Sum the upper tail directly so rare events do not lose precision in
% 1-CDF. For these short blocks, log binomial coefficients use only small
% products and avoid subtraction of large log-factorials.
bad = logChoose(K,D(end));
clean = logChoose(m-K,D(end));
total = logChoose(m,D(end));
pBad = zeros(numel(m),numel(D));
for j = 1:numel(D)
    d = D(j);
    x = (d/2+1):d;  % Exactly d/2 corruptions still leaves d/2 clean rows.
    logMass = bad(:,x+1) + clean(:,d-x+1) - total(:,d+1);
    pBad(:,j) = sum(exp(logMass),2);
end
lambda = (m./D).*pBad;
pPred = exp(-lambda);

% Interpolate log(lambda) between the two bracketing grid points.
target = log(log(2));
L = log(lambda);
d50 = NaN(size(m));
for i = 1:numel(m)
    j = find(L(i,:)<=target,1);
    if isempty(j), continue; end
    if L(i,j)==target
        d50(i) = D(j);
    elseif j>1 && isfinite(L(i,j))
        weight = (target-L(i,j-1))/(L(i,j)-L(i,j-1));
        d50(i) = D(j-1) + weight*(D(j)-D(j-1));
    end
end
end

function L = logChoose(N,dMax)
% Column k+1 holds log(nchoosek(N,k)). Impossible counts have log mass -Inf.
ratios = max(N-(0:dMax-1),0)./(1:dMax);
L = [zeros(numel(N),1), cumsum(log(ratios),2)];
end
