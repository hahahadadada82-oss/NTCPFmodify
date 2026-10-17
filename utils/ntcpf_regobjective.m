function F = ntcpf_regobjective(normY2,Y_mode,U,V,W,xi)
% Evaluate the regularized CP fitting objective of a dense three-way tensor.
% Reuse the original regularized objective implementation.
F = objfun_regu(xi,1,normY2,W,U,V,Y_mode{3});
end
