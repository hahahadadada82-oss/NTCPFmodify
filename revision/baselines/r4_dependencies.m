function report = r4_dependencies(methods, strict, legacy_history)
%R4_DEPENDENCIES Inspect external engines; never silently skip a baseline.
% report = r4_dependencies({'L-BFGS-B','GN'}) is read-only.
% r4_dependencies(methods,true) raises a descriptive error if any are absent.
if nargin < 1 || isempty(methods)
    methods = r4_method_ids();
end
if nargin < 2, strict = false; end
if nargin < 3, legacy_history='BF'; end
specs=r4_method_specs(methods,legacy_history);
methods={specs.id};
report = struct('requested',{methods},'methods',[], 'missing',{{}}, ...
    'all_available',true,'matlab_version',version,'platform',computer,'method_specs',specs);
items = repmat(struct('name','','family','','history','','canonical_id','', ...
    'available',false,'paths',struct,'note',''), ...
    1,numel(methods));
for k = 1:numel(methods)
    name = specs(k).family;
    items(k).name = methods{k};
    items(k).family=specs(k).family;
    items(k).history=specs(k).history;
    items(k).canonical_id=specs(k).canonical_id;
    switch name
        case {'AHALS','HER','HFB','HC','HA','HFA'}
            items(k).paths.runner = which('r4_run_block');
            items(k).available = ~isempty(items(k).paths.runner);
            items(k).note = 'Project block-method runner; no external solver.';
        case 'L-BFGS-B'
            items(k).paths.lbfgsb_wrapper = which('lbfgsb_wrapper');
            items(k).available = exist('lbfgsb_wrapper','file') == 3;
            items(k).note = ['Requires the compiled official L-BFGS-B-C MEX ', ...
                '(stephenbeckr/L-BFGS-B-C), not an unrelated lbfgsb.m.'];
        case 'GN'
            required = {'cpd_nls','cpd_core','nlsb_gndl','cpdgen','mtkrprod','mpcg'};
            available = true;
            for j = 1:numel(required)
                items(k).paths.(required{j}) = which(required{j});
                available = available && ~isempty(items(k).paths.(required{j}));
            end
            items(k).available = available;
            items(k).note = ['Requires a user-installed Tensorlab with its ', ...
                'cpd_nls/cpd_core and bound-constrained nlsb_gndl APIs.'];
        otherwise
            error('R4:Methods','Unknown method "%s".',methods{k});
    end
    if ~items(k).available
        report.missing{end+1} = methods{k}; %#ok<AGROW>
        report.all_available = false;
    end
end
report.methods = items;
if strict && ~report.all_available
    error('R4:MissingDependency', ...
        'Missing requested method(s): %s. See revision/baselines/README.md; no method was silently skipped.', ...
        strjoin(report.missing,', '));
end
end
