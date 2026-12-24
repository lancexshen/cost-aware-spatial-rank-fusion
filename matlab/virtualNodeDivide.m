% Split edges into round(length / SegmentDistance) segments. Store the
% midpoint, original linear edge index and normalized edge betweenness.
function virtualNode_List = virtualNodeDivide(A, positions, SegmentDistance)
N = size(A, 1);

distances_Sub = squareform(pdist(positions));
divideCoef = round(distances_Sub ./ SegmentDistance);

[EBC, ~] = edge_betweenness_bin(A);
norm_EBC = EBC ./ ((N)*(N-1));

[r, c] = find(triu(A) == 1);
linear_indices = sub2ind([N, N], r, c);
edge_C = divideCoef(linear_indices);

valid_mask = edge_C >= 1;
r = r(valid_mask);
c = c(valid_mask);
linear_indices = linear_indices(valid_mask);
edge_C = edge_C(valid_mask);

if isempty(edge_C)
    virtualNode_List = [];
    return;
end

rep_r = repelem(r, edge_C);
rep_c = repelem(c, edge_C);
rep_linear = repelem(linear_indices, edge_C);
rep_C = repelem(edge_C, edge_C);

k = ones(sum(edge_C), 1);
idx_reset = cumsum(edge_C(1:end-1)) + 1;
k(idx_reset) = 1 - edge_C(1:end-1);
k = cumsum(k);

x_i = positions(rep_r, 1);
y_i = positions(rep_r, 2);
x_j = positions(rep_c, 1);
y_j = positions(rep_c, 2);

f = (2 * k - 1) ./ (2 * rep_C);

x_ij = x_i + (x_j - x_i) .* f;
y_ij = y_i + (y_j - y_i) .* f;

edge_norm_EBC_ij = norm_EBC(rep_linear);

virtualNode_List = [x_ij, y_ij, rep_linear, edge_norm_EBC_ij];

end
