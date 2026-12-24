function Phi_alpha = simuDisintegration_greedy_ratio(A,N,M,V,alpha_range,nAlpha, ...
    nodesInCircle,virtualsInCircle,nodeCost,virtualCost,totalInitialCost)
% Recompute the marginal LCC-reduction/incremental-cost ratio after every attack.
I = speye(N); LCC0 = LargestConnectedComponent(A,I); currentLCC = LCC0;
B = A; spent = 0; available = true(M,1); Phi_alpha = zeros(1,nAlpha);
if isempty(V)
    forward = []; reverse = [];
else
    forward = V(:,3); [vr,vc] = ind2sub([N,N],forward); reverse = sub2ind([N,N],vc,vr);
end
for a = 1:nAlpha
    budget = alpha_range(a)*totalInitialCost;
    while true
        bestRatio = -inf; bestCircle = 0; bestCost = 0; bestLCC = currentLCC;
        for m = find(available)'
            ni = nodesInCircle{m}; vi = virtualsInCircle{m};
            incrementalCost = sum(nodeCost(ni))+sum(virtualCost(vi));
            if incrementalCost <= 0
                available(m) = false; continue;
            end
            if ~isempty(ni), oldRow = B(ni,:); oldCol = B(:,ni); end
            if ~isempty(vi)
                fi = forward(vi); ri = reverse(vi); oldF = B(fi); oldR = B(ri);
            end
            if ~isempty(ni), B(ni,:) = 0; B(:,ni) = 0; end
            if ~isempty(vi), B(fi) = 0; B(ri) = 0; end
            after = LargestConnectedComponent(B,I);
            ratio = (currentLCC-after)/incrementalCost;
            if ratio > bestRatio
                bestRatio = ratio; bestCircle = m; bestCost = incrementalCost; bestLCC = after;
            end
            if ~isempty(ni), B(ni,:) = oldRow; B(:,ni) = oldCol; end
            if ~isempty(vi), B(fi) = oldF; B(ri) = oldR; end
        end
        if bestCircle == 0 || spent+bestCost > budget, break; end
        spent = spent+bestCost; available(bestCircle) = false; currentLCC = bestLCC;
        ni = nodesInCircle{bestCircle}; vi = virtualsInCircle{bestCircle};
        if ~isempty(ni), B(ni,:) = 0; B(:,ni) = 0; nodeCost(ni) = 0; end
        if ~isempty(vi)
            fi = forward(vi); ri = reverse(vi); B(fi) = 0; B(ri) = 0; virtualCost(vi) = 0;
        end
    end
    Phi_alpha(a) = LCC0-currentLCC;
end
end
