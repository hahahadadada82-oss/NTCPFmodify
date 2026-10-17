function P = ntcpf_mode_rhs(mode,Y_mode,U,V,W)
% Right-hand side MTTKRP for the dense three-way CP update.
% The Khatri-Rao order matches the existing CP implementation.
switch mode
    case 1
        P = Y_mode{1}*kr(V,W);
    case 2
        P = Y_mode{2}*kr(U,W);
    case 3
        P = Y_mode{3}*kr(U,V);
    otherwise
        error('ntcpf_mode_rhs:InvalidMode', ...
            'Only the three CP factor modes are supported.');
end
end
