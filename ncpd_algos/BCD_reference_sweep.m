function [U,V,W,cache,info] = BCD_reference_sweep(Y_mode,U,V,W,xi,inneritermax,first_cache)
% Fixed cyclic reference map: one HALS column sweep in EACH factor.
% Each column subproblem is minimized exactly; an entire factor NNLS need
% not be solved exactly. For xi>0 this fixed finite composition is continuous
% and strictly decreases the ridge objective unless every column is unchanged.
% The legacy inneritermax argument is accepted but intentionally not used.
% Optional cache is valid for any last factor with THESE returned U and V.

if nargin < 6, inneritermax = []; end %#ok<NASGU>
if nargin < 7, first_cache = []; end
[Pu,Qu,reused] = ntcpf_first_products(Y_mode,{U,V,W},first_cache);
[U,iu] = BCD_blkUpdt(xi,U,Qu,Pu,1,0);
GU=U'*U; GW=W'*W;
Qv = GU.*GW;
Pv = ntcpf_mode_rhs(2,Y_mode,U,V,W);
[V,iv] = BCD_blkUpdt(xi,V,Qv,Pv,1,0);
GV=V'*V;
Qw = GU.*GV;
Pw = ntcpf_mode_rhs(3,Y_mode,U,V,W);
[W,iw] = BCD_blkUpdt(xi,W,Qw,Pw,1,0);
cache = struct('mode',3,'P',Pw,'Q',Qw,'U',U,'V',V,'Ugram',GU,'Vgram',GV);
info.mttkrp = 3-double(reused);
info.reused_mttkrp = double(reused);
info.sweeps = iu.sweeps+iv.sweeps+iw.sweeps;
info.column_updates = iu.column_updates+iv.column_updates+iw.column_updates;
info.fixed_one_pass = true;
end
