function [C,names,details] = compute_expanded_centralities(A)
%COMPUTE_EXPANDED_CENTRALITIES Compute 12 pre-specified node centralities.

A = double((A ~= 0) | (A' ~= 0));
A(1:size(A,1)+1:end) = 0;
N = size(A,1);
G = graph(A);
Asp = sparse(A);

degreeRaw = sum(A,2);
betweennessRaw = centrality(G,'betweenness');
eigenvectorRaw = centrality(G,'eigenvector');
closenessRaw = centrality(G,'closeness');
pageRankRaw = centrality(G,'pagerank');

D = distances(G);
D(1:N+1:end) = inf;
inverseD = zeros(size(D));
finiteMask = isfinite(D) & D > 0;
inverseD(finiteMask) = 1./D(finiteMask);
harmonicRaw = sum(inverseD,2);
clear D inverseD finiteMask

lambdaMax = abs(eigs(Asp,1,'largestabs'));
katzAlpha = 0.9/max(lambdaMax,eps);
katzRaw = (speye(N)-katzAlpha*Asp)\ones(N,1)-ones(N,1);
katzRaw = max(real(katzRaw),0);

[kCoreRaw,~] = kcoreness_centrality_bu(A);
kCoreRaw = kCoreRaw(:);

excessDegree = max(degreeRaw-1,0);
distanceTwo = spones(Asp*Asp);
distanceTwo(Asp ~= 0) = 0;
distanceTwo(1:N+1:end) = 0;
collectiveInfluenceRaw = excessDegree.*(distanceTwo*excessDegree);

inverseDegree = zeros(N,1);
positiveDegree = degreeRaw > 0;
inverseDegree(positiveDegree) = 1./degreeRaw(positiveDegree);
neighborInverseDegree = Asp*inverseDegree;
bridgingCoefficient = zeros(N,1);
validBridge = positiveDegree & neighborInverseDegree > 0;
bridgingCoefficient(validBridge) = inverseDegree(validBridge)./neighborInverseDegree(validBridge);
bridgingRaw = betweennessRaw.*bridgingCoefficient;

subgraphRaw = subgraph_centrality(full(A));
subgraphRaw = real(subgraphRaw(:));

previousRng = rng;
cleanupRng = onCleanup(@()rng(previousRng));
rng(20261008,'twister');
[communityIndex,modularity] = community_louvain(A);
participationRaw = participation_coef(A,communityIndex);
participationRaw = participationRaw(:);

raw = [degreeRaw,betweennessRaw,eigenvectorRaw,closenessRaw,pageRankRaw, ...
    harmonicRaw,katzRaw,kCoreRaw,collectiveInfluenceRaw,bridgingRaw, ...
    subgraphRaw,participationRaw];
names = {'DC','BC','EC','CC','PR','HC','Katz','KCore','CI2','Bridge','Subgraph','Participation'};
C = zeros(size(raw));
for j = 1:size(raw,2)
    C(:,j) = safe_rescale(raw(:,j),0.01,1);
end

details = struct('names',{names},'katzAlpha',katzAlpha,'ciRadius',2, ...
    'communityMethod','BCT community_louvain, gamma=1, fixed RNG seed 20261008', ...
    'communityModularity',modularity,'rawMin',min(raw,[],1),'rawMax',max(raw,[],1));
clear cleanupRng
end

function y = safe_rescale(x,a,b)
x = real(x(:));
x(~isfinite(x)) = 0;
lo = min(x); hi = max(x);
if hi <= lo
    y = ones(size(x))*a;
else
    y = a+(b-a)*(x-lo)/(hi-lo);
end
end
