function mode = r4_collinearity_mode(spec)
%R4_COLLINEARITY_MODE Resolve the meaning of a case's collinearity target.
% Missing fields in archived manifests mean the original mean-cosine model.
% Sparse and rank-one cases have no controlled pairwise-cosine target.
mode='mean';
if isfield(spec,'collinearity_mode') && ~isempty(spec.collinearity_mode)
    value=spec.collinearity_mode;
    assert((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)), ...
        'r4_collinearity_mode:Mode','collinearity_mode must be a text scalar.');
    mode=lower(strtrim(char(value)));
end
assert(any(strcmp(mode,{'mean','pairwise','not_applicable'})), ...
    'r4_collinearity_mode:Mode','Use collinearity_mode=mean or pairwise.');
if strcmpi(spec.kind,'sparse') || spec.rank==1
    mode='not_applicable';
else
    assert(~strcmp(mode,'not_applicable'), ...
        'r4_collinearity_mode:Mode','Dense rank>1 factors require mean or pairwise collinearity.');
end
end
