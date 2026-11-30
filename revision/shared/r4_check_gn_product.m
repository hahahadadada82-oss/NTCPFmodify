function report = r4_check_gn_product()
%R4_CHECK_GN_PRODUCT Check the CP Gauss-Newton product independently.
% Builds a small explicit residual Jacobian by tensor-entry indices, without
% using Gram matrices, Khatri-Rao products, or the implementation under test.
% The reference is J'*(J*v)+xi*v, not the full objective Hessian. No Tensorlab
% installation or benchmark data are required.
saved_rng = rng; restore_rng = onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(81307,'twister');
names = {'three_way','four_way','rank_one','trailing_singleton', ...
    'four_way_trailing_singleton','zero_columns','matrix'};
dimensions = {[4 5 3],[3 2 4 2],[2 3 4],[3 2 1], ...
    [2 3 2 1],[3 2 4],[3 4]};
ranks = [2 3 1 2 2 3 2];
ridge_values = [0 1e-3];
case_reports = repmat(struct('name','','dims',[],'rank',0, ...
    'relative_error',0,'cached_difference',0,'complex_linearity_error',0), ...
    1,numel(names));

for c = 1:numel(names)
    dims = dimensions{c};
    U = cell(1,numel(dims));
    for n = 1:numel(dims), U{n} = 0.1+rand(dims(n),ranks(c)); end
    if strcmp(names{c},'zero_columns')
        % These zeros make division by a full Hadamard Gram product invalid.
        U{1}(:,2) = 0; U{2}(:,3) = 0; U{3}(:,1) = 0;
    end
    grams = cellfun(@(A)A.'*A,U,'UniformOutput',false);
    J = explicit_cp_jacobian(U);
    real_direction = randn(size(J,2),1);
    imag_direction = randn(size(J,2),1);
    directions = {real_direction,imag_direction, ...
        real_direction+1i*imag_direction};
    largest_error = 0; largest_cached_difference = 0;
    largest_linearity_error = 0;
    for xi = ridge_values
        products = cell(1,numel(directions));
        for d = 1:numel(directions)
            v = directions{d};
            expected = J.'*(J*v)+xi*v;
            products{d} = r4_gn_product(U,v,xi);
            cached = r4_gn_product(U,v,xi,grams);
            assert(isequal(size(products{d}),size(v)) && ...
                isequal(size(cached),size(v)), ...
                'Gauss-Newton product must preserve the direction-vector shape.');
            assert(all(isfinite(products{d})) && all(isfinite(cached)), ...
                'Gauss-Newton product contains a nonfinite entry.');
            scale = max(1,norm(expected));
            largest_error = max([largest_error, ...
                norm(products{d}-expected)/scale,norm(cached-expected)/scale]);
            largest_cached_difference = max(largest_cached_difference, ...
                norm(products{d}-cached)/scale);
        end
        % Tensorlab may supply complex-typed directions for a real problem.
        % The real Gramian must act complex-linearly; conjugating v is wrong.
        linearity_error = norm(products{3}-(products{1}+1i*products{2}))/ ...
            max(1,norm(products{3}));
        largest_linearity_error = max(largest_linearity_error,linearity_error);
    end
    assert(largest_error < 5e-12, ...
        'CP Gauss-Newton product disagrees with the explicit Jacobian.');
    assert(largest_cached_difference < 5e-12, ...
        'Cached and uncached CP Gauss-Newton products disagree.');
    assert(largest_linearity_error < 5e-12, ...
        'CP Gauss-Newton product is not complex-linear in the direction.');
    case_reports(c) = struct('name',names{c},'dims',dims,'rank',ranks(c), ...
        'relative_error',largest_error, ...
        'cached_difference',largest_cached_difference, ...
        'complex_linearity_error',largest_linearity_error);
end
report = struct('passed',true,'case_count',numel(names), ...
    'max_relative_error',max([case_reports.relative_error]), ...
    'max_cached_difference',max([case_reports.cached_difference]), ...
    'max_complex_linearity_error',max([case_reports.complex_linearity_error]), ...
    'tested_ridge_values',ridge_values,'cases',case_reports);
disp(report);
end

function J = explicit_cp_jacobian(U)
% Column order is mode, then CP component, then factor row (MATLAB U(:)).
dims = cellfun(@(A)size(A,1),U);
rank = size(U{1},2);
order = numel(U);
offsets = [0 cumsum(cellfun(@numel,U))];
J = zeros(prod(dims),offsets(end));
subscripts = cell(1,order);
for tensor_index = 1:prod(dims)
    [subscripts{:}] = ind2sub(dims,tensor_index);
    for n = 1:order
        for r = 1:rank
            value = 1;
            for m = 1:order
                if m ~= n, value = value*U{m}(subscripts{m},r); end
            end
            column = offsets(n)+(r-1)*dims(n)+subscripts{n};
            J(tensor_index,column) = value;
        end
    end
end
end
