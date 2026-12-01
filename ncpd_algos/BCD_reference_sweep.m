function [U,V,W,cache,info] = BCD_reference_sweep(Y_mode,U,V,W,xi,inneritermax,first_cache)
% Fixed reference: one cyclic ridge-HALS column sweep in EACH factor.
% Each coordinate is minimized with the same xi as the global objective.
% An entire factor NNLS is not claimed to be solved exactly. The original
% inner loop structure and squared-change stopping rule are retained.
% The legacy inneritermax argument is accepted but intentionally not used.
% Optional cache is valid for any last factor with THESE returned U and V.

if nargin < 6, inneritermax = []; end %#ok<NASGU>
if nargin < 7, first_cache = []; end
[Pu,Qu,reused] = ntcpf_first_products(Y_mode,{U,V,W},first_cache);
U = BCD_blkUpdt(xi,U,Qu,Pu,1);
GU=U'*U; GW=W'*W;
Qv = GU.*GW;
Pv = ntcpf_mode_rhs(2,Y_mode,U,V,W);
V = BCD_blkUpdt(xi,V,Qv,Pv,1);
GV=V'*V;
Qw = GU.*GV;
Pw = ntcpf_mode_rhs(3,Y_mode,U,V,W);
W = BCD_blkUpdt(xi,W,Qw,Pw,1);
cache = struct('mode',3,'P',Pw,'Q',Qw,'U',U,'V',V,'Ugram',GU,'Vgram',GV);
info.mttkrp = 3-double(reused);
info.reused_mttkrp = double(reused);
% Exactly one pass was requested for each factor, so these counts are known
% without instrumenting the inner routine.
info.sweeps = 3;
info.column_updates = 3*size(U,2);
info.fixed_one_pass = true;
info.inner_solver = 'ridge_ahals_squared_update_v1';
end
