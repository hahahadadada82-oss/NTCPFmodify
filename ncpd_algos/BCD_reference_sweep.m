function [U,V,W,cache,info] = BCD_reference_sweep(Y_mode,U,V,W,xi,inneritermax,first_cache)
% Fixed reference: one sweep of the ORIGINAL AHALS kernel in EACH factor.
% The original update, damping and zero-row safeguard are preserved. With
% xi>0 this is not an exact ridge-column minimizer; do not attach the prior
% exact-ridge strict-descent theorem to this implementation automatically.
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
% without changing or instrumenting the original inner routine.
info.sweeps = 3;
info.column_updates = 3*size(U,2);
info.fixed_one_pass = true;
info.inner_solver = 'original_ahals_v1';
end
