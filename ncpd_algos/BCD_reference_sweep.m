function [U,V,W,cache,info] = BCD_reference_sweep(Y_mode,U,V,W,xi,inneritermax)
% Fixed cyclic reference map: one HALS column sweep in EACH factor.
% Each column subproblem is minimized exactly; an entire factor NNLS need
% not be solved exactly. For xi>0 this fixed finite composition is continuous
% and strictly decreases the ridge objective unless every column is unchanged.
% The legacy inneritermax argument is accepted but intentionally not used.
% Optional cache is valid for any last factor with THESE returned U and V.

if nargin < 6, inneritermax = []; end %#ok<NASGU>
Qu = (V'*V).*(W'*W);
Pu = ntcpf_mode_rhs(1,Y_mode,U,V,W);
[U,iu] = BCD_blkUpdt(xi,U,Qu,Pu,1,0);
Qv = (U'*U).*(W'*W);
Pv = ntcpf_mode_rhs(2,Y_mode,U,V,W);
[V,iv] = BCD_blkUpdt(xi,V,Qv,Pv,1,0);
Qw = (U'*U).*(V'*V);
Pw = ntcpf_mode_rhs(3,Y_mode,U,V,W);
[W,iw] = BCD_blkUpdt(xi,W,Qw,Pw,1,0);
cache = struct('mode',3,'P',Pw,'Q',Qw,'U',U,'V',V);
info.mttkrp = 3;
info.sweeps = iu.sweeps+iv.sweeps+iw.sweeps;
info.column_updates = iu.column_updates+iv.column_updates+iw.column_updates;
info.fixed_one_pass = true;
end
