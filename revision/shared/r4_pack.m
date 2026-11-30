function x = r4_pack(U)
%R4_PACK Stack factor matrices in mode order, using MATLAB column order.
if ~iscell(U) || isempty(U)
    error('R4:InvalidFactors', 'Factors must be a nonempty cell array.');
end
parts = cell(1, numel(U));
for n = 1:numel(U)
    if ~isnumeric(U{n}) || ~isreal(U{n}) || any(~isfinite(U{n}(:)))
        error('R4:InvalidFactors', 'All factor entries must be finite and real.');
    end
    parts{n} = double(U{n}(:));
end
x = vertcat(parts{:});
end
