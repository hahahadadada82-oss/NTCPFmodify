function A = BCD_blkUpdt( xi, A, Q, P, itermax, inner_tolerance)
% This code is written by Andersen Man Shun Ang.
% Perform a block update on block A for BCD and herBCD
% Ridge correction: solve 0.5*||M-A*K'||_F^2 + 0.5*xi*||A||_F^2.
% Five-input calls retain the default norm ratio 0.1. The optional sixth
% input sets the relative Frobenius-norm ratio in [0,1]. Cyclic coordinate
% updates are unchanged. Inner stopping follows Gillis--Glineur (2012),
% Eq. (3.2)/Algorithm 3. P=M*K and Q=K'*K do NOT contain xi.
% === INPATS ==============================================================
% A        : the block variable 
% Q,P      : coefficients used for updating A
% itermax  : max number of iterarion for this block update
% inner_tolerance : optional norm-change ratio, default 0.1; squared internally
% === OUTPUTS =============================================================
% A
if nargin<6, inner_tolerance=0.1; end
if ~isnumeric(inner_tolerance) || ~isreal(inner_tolerance) || ...
        ~isscalar(inner_tolerance) || ~isfinite(inner_tolerance) || ...
        inner_tolerance<0 || inner_tolerance>1
    error('BCD_blkUpdt:InnerTolerance', ...
        'inner_tolerance must be a real finite scalar in [0,1]; it is a norm ratio.');
end
A  = nnlsHALSupdt_jec(xi, Q,P',A',itermax,double(inner_tolerance))';
end

%%
function V = nnlsHALSupdt_jec(xi, UtU,UtM,V,maxiter,delta)
    % Computes an approximate sol of 
    %       min_{V >= 0} 0.5*||M-UV||_F^2 + 0.5*xi*||V||_F^2
    % using cyclic coordinate updates. 
    % === Input ===============================================================
    % M  : m-by-n matrix 
    % U  : m-by-r matrix
    % V  : r-by-n initialization matrix 
    %      default: one non-zero entry per column corresponding to the 
    %      clostest column of U of the corresponding column of M 
    % maxiter: upper bound on the number of iterations (default=500).
    %
    % Remark. M, U and V are not required to be nonnegative. 
    % === Output ==============================================================
    % V  : an r-by-n nonnegative matrix \approx argmin_{V >= 0} ||M-UV||_F^2
    % === Reference ===========================================================
    % N. Gillis and F. Glineur, Accelerated Multiplicative Updates and 
    % Hierarchical ALS Algorithms for Nonnegative Matrix Factorization, 
    % Neural Computation 24 (4): 1085-1105, 2012.
    if nargin <= 3  maxiter = 1000; end % default 500 iterations
    
    r = size(UtU,1); 
    
    if nargin <= 2 || isempty(V) 
      V = pinv(UtU)*UtM; % Least Squares
      V = max(V,0); 
      alpha = sum(sum( (UtM).*V ))./sum(sum( (UtU).*(V*V'))); 
      V = alpha*V; 
    end
    
    % Gillis--Glineur (2012), Eq. (3.2) and Algorithm 3:
    % ||V^i-V^(i-1)||_F <= delta*||V^1-V^0||_F.
    % Each row is updated once per sweep, so nodelta accumulates its squared
    % Frobenius change. Compare with delta^2, not delta. For delta=0.01,
    % the squared-change threshold is 1e-4; delta=0.1 gives 0.01.
    % maxiter remains the caller's cap (500 in the formal experiments),
    % rather than the paper's cost-based floor(1+alpha*rho) cap.
    % delta=0 stops only at zero recorded change (or the scan cap);
    % delta=1 stops after the first complete scan.
    eps0  = 0;
    for i = 1:maxiter
    nodelta = 0; 
      for k = 1 : r
        curvature = UtU(k,k)+xi;
        if curvature == 0 && all(UtU(k,:)==0) && all(UtM(k,:)==0)
            % With xi=0 this coordinate objective is flat. Retaining its
            % feasible current value is a minimizer and avoids 0/0.
            deltaV = zeros(size(V(k,:)));
        elseif curvature <= 0 || ~isfinite(curvature)
            error('BCD_blkUpdt:InvalidDiagonal','HALS curvature must be positive unless the coordinate is flat.');
        else
            % The -xi*V term makes the new value max(0,b/(q+xi)),
            % the ridge coordinate minimizer written in increment form.
            deltaV = max((UtM(k,:)-UtU(k,:)*V-xi*V(k,:))/curvature,-V(k,:));
        end
        V(k,:) = V(k,:) + deltaV;
        nodelta = nodelta + deltaV*deltaV';%used to compute norm(V0-V,'fro')^2;
        % A zero coordinate is a valid constrained minimizer. Do not revive
        % it after minimization, which could increase the ridge objective.
      end
      if (i==1)   eps0 = nodelta; end
      % Inclusive stopping also exits after the first sweep if eps0==0.
      if nodelta <= delta^2*eps0
          break;
      end
    end
end%EOF
