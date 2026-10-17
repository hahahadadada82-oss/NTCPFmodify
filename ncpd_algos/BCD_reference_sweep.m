function [U,V,W] = BCD_reference_sweep(Y_mode,U,V,W,xi,inneritermax)
% One full cyclic reference BCD sweep, ALWAYS from the saved checkpoint.
%
% This uses exactly the same regularized block subproblem as HalpernBCD.
% Its analysis assumes each BCD_blkUpdt call returns an EXACT minimizer.
% Finite inneritermax makes this a numerical approximation of that sweep.

Qu = (V'*V).*(W'*W);
Pu = ntcpf_mode_rhs(1,Y_mode,U,V,W);
U = max(0,BCD_blkUpdt(xi,U,Qu,Pu,inneritermax));

Qv = (U'*U).*(W'*W);
Pv = ntcpf_mode_rhs(2,Y_mode,U,V,W);
V = max(0,BCD_blkUpdt(xi,V,Qv,Pv,inneritermax));

Qw = (U'*U).*(V'*V);
Pw = ntcpf_mode_rhs(3,Y_mode,U,V,W);
W = max(0,BCD_blkUpdt(xi,W,Qw,Pw,inneritermax));
end
