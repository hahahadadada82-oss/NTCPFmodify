function [D,train_codes,active] = r4u_mnist_frozen_dictionary(factors)
%R4U_MNIST_FROZEN_DICTIONARY Normalize spatial CP columns; preserve train fit.
% For X(:,:,i) = sum_r A(:,r) B(:,r)' C(i,r), the dictionary consists of
% vec of unit-norm rank-one spatial factors: kron(B(:,r),A(:,r)).
% Multiply the corresponding train code C(:,r) by ||A_r||*||B_r||.
% Inactive zero-spatial columns cannot represent any image; set codes zero.
assert(iscell(factors)&&numel(factors)==3,'Expected three nonnegative CP factors.');
A=double(factors{1}); B=double(factors{2}); C=double(factors{3});
R=size(A,2);
assert(size(B,2)==R&&size(C,2)==R&&R>0&&size(A,1)>0&&size(B,1)>0, ...
    'Inconsistent CP factors.');
for a={A,B,C}
    z=a{1};
    assert(isreal(z)&&all(isfinite(z(:)))&&all(z(:)>=0),'Invalid nonnegative factors.');
end
nA=zeros(1,R); nB=zeros(1,R);
for r=1:R, nA(r)=norm(A(:,r)); nB(r)=norm(B(:,r)); end
assert(all(isfinite(nA))&&all(isfinite(nB)),'Nonfinite spatial column norms.');
active=nA>0 & nB>0;
assert(any(active),'All spatial components are inactive.');
An=A(:,active)./nA(active); Bn=B(:,active)./nB(active);
D=zeros(size(A,1)*size(B,1),nnz(active));
for r=1:size(D,2)
    D(:,r)=kron(Bn(:,r),An(:,r));
end
train_codes=zeros(size(C));
% Scale one factor at a time; no data-dependent test normalization.
train_codes(:,active)=(C(:,active).*nA(active)).*nB(active);
assert(all(isfinite(D(:)))&&all(isfinite(train_codes(:))), ...
    'Spatial normalization overflows; invalid representation.');
assert(max(abs(sum(D.^2,1)-1))<1e-10,'Normalized atoms must have unit norm.');
end
