function [normY2,Y_mode] = dim_norm_mode(Y)
% This code is written by Andersen Man Shun Ang.
% Prepare squared tensor norm and the three mode unfoldings for CP fitting.
% Y must be a dense double-precision third-order input tensor.
if ~isa(Y,'double')
    error('dim_norm_mode:InputType', ...
        'Y must be a dense double-precision tensor for CP factorization.');
end

dims = [size(Y,1),size(Y,2),size(Y,3)];
normY2 = Y(:)'*Y(:);
Y_mode = unfold3mode(Y,dims);
end
