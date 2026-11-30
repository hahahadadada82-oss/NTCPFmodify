function P = r4_mttkrp(U, problem, mode)
%R4_MTTKRP Shared dense matricized tensor times Khatri-Rao product.
% This deliberately makes the unfolding/product order explicit. The data
% contraction costs O(R*prod(dims)); factor-only Gram work is separate.
if mode < 1 || mode > problem.order || mode ~= floor(mode)
    error('R4:InvalidMode', 'Invalid tensor mode.');
end
modes = [problem.order:-1:mode+1, mode-1:-1:1];
P = problem.Ymode{mode} * r4_khatri_rao(U, modes);
end
