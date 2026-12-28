function [Z,info] = r4u_mnist_encode_nnls(D,X,options)
%R4U_MNIST_ENCODE_NNLS Fixed-dictionary NNLS for held-out image columns.
% min_{z>=0} 0.5*||D*z-x||_2^2 independently for each test column.
% Batched FISTA on a shared Gram matrix; identical residual-based stopping
% for every method. Difficult columns use lsqnonneg and are rechecked.
% No test labels accepted or used. No dictionary updates.
assert(isreal(D)&&isreal(X)&&size(D,1)==size(X,1)&& ...
    all(isfinite(D(:)))&&all(isfinite(X(:)))&& ...
    all(D(:)>=0)&&all(X(:)>=0),'Invalid fixed dictionary or test images.');
assert(~isempty(D)&&size(D,2)>0&&size(X,2)>0,'Expected nonempty dictionary/images.');
tol=double(options.encoding_tol); maxit=double(options.encoding_max_iters);
batch=double(options.encoding_batch_size);
validateattributes(tol,{'double'},{'scalar','real','finite','positive'});
validateattributes(maxit,{'double'},{'scalar','finite','positive','integer'});
validateattributes(batch,{'double'},{'scalar','finite','positive','integer'});
G=D.'*D; L=norm(G,2);
assert(isfinite(L)&&L>0,'Degenerate frozen dictionary.');
R=size(D,2); N=size(X,2); Z=zeros(R,N);
fallback=0; solver_exception=0; all_residuals=NaN(1,N);
for lo=1:batch:N
    ix=lo:min(N,lo+batch-1); V=X(:,ix); B=D.'*V;
    % Nonnegative scaled matched-filter initialization, FISTA momentum.
    z=max(B/L,0); q=z; t=1;
    denom=max(1,max(abs(B),[],1)); res=relative_kkt(z,G,B,denom);
    for iter=1:maxit
        if all(res<=tol), break; end
        z_new=max(q-(G*q-B)/L,0);
        t_new=(1+sqrt(1+4*t^2))/2;
        q=z_new+((t-1)/t_new)*(z_new-z);
        z=z_new; t=t_new;
        % A projected-gradient KKT residual (no test labels, no fit-only
        % tolerance) is checked at actual projected feasible iterates.
        if mod(iter,10)==0 || iter==maxit
            res=relative_kkt(z,G,B,denom);
            % Adaptive momentum restart improves numerical reliability.
            if mod(iter,50)==0, q=z; t=1; end
        end
    end
    res=relative_kkt(z,G,B,denom);
    bad=find(~isfinite(res)|res>tol);
    for j=reshape(bad,1,[])
        fallback=fallback+1;
        if ~isempty(which('lsqnonneg'))
            try
                op=optimset('Display','off','TolX',1e-12,'MaxIter',max(2000,50*R));
                candidate=lsqnonneg(D,V(:,j),op);
                val=relative_kkt(candidate,G,B(:,j),denom(j));
                if all(isfinite(candidate)) && all(candidate>=0) && isfinite(val) && ...
                        (val<=res(j) || ~isfinite(res(j)))
                    z(:,j)=candidate; res(j)=val;
                end
            catch
                solver_exception=solver_exception+1;
            end
        else
            solver_exception=solver_exception+1;
        end
    end
    Z(:,ix)=z; all_residuals(ix)=relative_kkt(z,G,B,denom);
end
info=struct('fallback_count',fallback,'solver_exception_count',solver_exception, ...
    'unconverged_count',nnz(~isfinite(all_residuals)|all_residuals>tol), ...
    'max_kkt',max(all_residuals),'per_image_kkt',all_residuals);
if any(~isfinite(all_residuals)), info.max_kkt=Inf; end
assert(all(Z(:)>=0),'Internal NNLS error: infeasible code.');
end

function res=relative_kkt(z,G,B,denom)
g=G*z-B;
res=max(abs(z-max(z-g,0)),[],1)./denom;
end
