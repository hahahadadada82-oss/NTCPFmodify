function [Zdprime,Z,U] = test_CreateTensor_sparse(dims,R,sparsity,l1,l2)
% generate the random original tensor
% Input:
% dims          : dimensions of the orginal tensor
% R             : rank
% l1            : coefficient of homoscedastic noise
% l2            : coefficient of heteroscedastic noise
% sparsity      : the zero ratio
%------------------------------------------------
% Output:
% Zprime        : the tensor generated without noise
% Z             : the tensor generated with noise
% U             : the real factor matrices
U = cell(3,1);
%rng(par)
for n=1:3
    % Cenerate a random matrix
    M = rand(dims(n), R);
    zero_mask = rand(dims(n), R) < (1-sparsity);
    M(zero_mask) = 0;
    M = max(M * 10,0); 
    U{n} = M;
end
Z = ktensor(U); 
Zfull = full(Z);
% Generate two random tensors
N1 = tensor(randn(dims));
N2 = tensor(randn(dims));
nZ = norm(Zfull);
nN1 = norm(N1);
% Modify Z with the two different types of noise
Zprime = Zfull+1/sqrt(100/l1-1)*nZ/nN1*N1;
nZprime = norm(Zprime);
N2Zprime = N2.*Zprime;
nN2Zprime = norm(N2Zprime);
Zdprime = Zprime+1/sqrt(100/l2-1)*nZprime/nN2Zprime*N2Zprime;

end