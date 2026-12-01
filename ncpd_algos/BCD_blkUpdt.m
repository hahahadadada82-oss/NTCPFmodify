function A = BCD_blkUpdt( xi, A, Q, P, itermax)
% This code is written by Andersen Man Shun Ang.
% Perform a block update on block A for BCD and herBCD
% Ridge correction: solve 0.5*||M-A*K'||_F^2 + 0.5*xi*||A||_F^2.
% Preserve the original five-input interface, cyclic order, and squared
% update stopping rule. P=M*K and Q=K'*K do NOT contain xi.
% === INPATS ==============================================================
% A        : the block variable 
% Q,P      : coefficients used for updating A
% itermax  : max number of iterarion for this block update
% === OUTPUTS =============================================================
% A
A  = nnlsHALSupdt_jec(xi, Q,P',A',itermax)';   
end

%%
function V = nnlsHALSupdt_jec(xi, UtU,UtM,V,maxiter)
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
    
    % Stopping condition depending on evolution of the iterate V : 
    % Stop when the accumulated SQUARED change is below delta times the
    % first sweep's squared change (or the original iteration cap is met).
    % where V^{k} is the kth iterate. 
    delta = 0.1; % inner loop stopping criterion for A-HALS. 
    eps0  = 0; 
    i     = 1; % iteration counter
    eps   = 1; 
    while eps >= delta*eps0 && i <= maxiter %Maximum number of iterations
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
      eps = nodelta; 
    i = i + 1; 
    end
end%EOF
