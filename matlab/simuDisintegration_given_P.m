% Reuse the ordering at increasing budgets, charging each element only once.
function [Phi_alpha, Circle_alpha] = simuDisintegration_given_P(A, N, M, ...
    virtualNode_List, alpha_range, nAlpha, sortedIndices, nodesInCircle, virtualsInCircle, ...
    nodesCost_List, virtualsCost_List, total_initial_cost)

Phi_alpha = zeros(1, nAlpha);
Circle_alpha = cell(1, nAlpha);

I_N = speye(N);
LCC0 = LargestConnectedComponent(A,I_N);

B = A;

totalCost = 0;
ptr = 1;

if ~isempty(virtualNode_List)
    all_v_forward = virtualNode_List(:, 3);
    [v_row, v_col] = ind2sub([N, N], all_v_forward);
    all_v_reverse = sub2ind([N, N], v_col, v_row);
else
    all_v_forward = [];
    all_v_reverse = [];
end

for alpha_index = 1:nAlpha
    alpha = alpha_range(alpha_index);
    costLimit = alpha * total_initial_cost;

    while ptr <= M
        i = sortedIndices(ptr);
        n_idx = nodesInCircle{i};
        v_idx = virtualsInCircle{i};

        tempCost = sum(nodesCost_List(n_idx)) + sum(virtualsCost_List(v_idx));

        if totalCost + tempCost > costLimit
            break;
        end

        totalCost = totalCost + tempCost;

        if ~isempty(n_idx)
            B(n_idx, :) = 0;
            B(:, n_idx) = 0;
            nodesCost_List(n_idx) = 0;
        end

        if ~isempty(v_idx)
            lin_idx_forward = all_v_forward(v_idx);
            lin_idx_reverse = all_v_reverse(v_idx);
            B(lin_idx_forward) = 0;
            B(lin_idx_reverse) = 0;
            virtualsCost_List(v_idx) = 0;
        end

        ptr = ptr + 1;
    end

    Circle_alpha{1, alpha_index} = sortedIndices(1:ptr-1);

    LCC_temp = LargestConnectedComponent(B,I_N);
    Phi_alpha(1, alpha_index) = LCC0 - LCC_temp;
end
end
