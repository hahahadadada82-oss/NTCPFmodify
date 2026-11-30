function K = r4_khatri_rao(U, modes)
%R4_KHATRI_RAO Columnwise Kronecker product in the supplied mode order.
% For mode-n MTTKRP pass the OTHER modes in descending order.
R = size(U{1}, 2);
if isempty(modes), K = ones(1, R); return; end
K = U{modes(1)};
for j = 2:numel(modes)
    B = U{modes(j)};
    if size(B,2) ~= R
        error('R4:FactorRankMismatch', 'All factor matrices must have the same column count.');
    end
    nK = size(K,1); nB = size(B,1);
    K = reshape(bsxfun(@times, reshape(B, nB, 1, R), ...
        reshape(K, 1, nK, R)), nB*nK, R);
end
end
