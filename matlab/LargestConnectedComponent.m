% Return zero if no edge survives, including for isolated vertices.
function LCC = LargestConnectedComponent(A,I_N)

if isempty(A)
    LCC = 0;
    return;
end
if nnz(A) == 0
    LCC = 0;
    return;
end

[~, ~, r, ~] = dmperm(A + I_N);

LCC = max(diff(r));


end
