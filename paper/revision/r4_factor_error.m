function result = r4_factor_error(U,Utrue)
% One shared component permutation for every mode, with unit-norm columns.
% Direction error does not measure component weights; weights are reported
% separately. Undefined directions of zero columns are flagged, not hidden.
N=numel(U); R=size(U{1},2);
cost=zeros(R,R); A=cell(1,N); B=A;
estimated_weights=ones(1,R); true_weights=ones(1,R);
valid=true;
for n=1:N
    la=sqrt(sum(U{n}.^2,1)); lb=sqrt(sum(Utrue{n}.^2,1));
    valid=valid && all(la>0) && all(lb>0);
    estimated_weights=estimated_weights.*la; true_weights=true_weights.*lb;
    A{n}=bsxfun(@rdivide,U{n},max(la,realmin));
    B{n}=bsxfun(@rdivide,Utrue{n},max(lb,realmin));
    cost=cost+bsxfun(@plus,sum(A{n}.^2,1)',sum(B{n}.^2,1))-2*A{n}'*B{n};
end
assignment=munkres(max(cost,0));
assert(all(assignment>0),'Shared component assignment must be complete.');
error_by_mode=zeros(1,N);
for n=1:N
    error_by_mode(n)=norm(A{n}-B{n}(:,assignment),'fro')/max(norm(B{n},'fro'),realmin);
end
result.permutation=assignment;
result.direction_error=mean(error_by_mode);
result.direction_error_by_mode=error_by_mode;
result.weight_error=norm(estimated_weights-true_weights(assignment))/max(norm(true_weights),realmin);
result.no_zero_columns=valid;
if ~valid
    result.direction_error=NaN;
    result.direction_error_by_mode(:)=NaN;
end
end
