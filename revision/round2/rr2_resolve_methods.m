function cfg = rr2_resolve_methods(cfg)
%RR2_RESOLVE_METHODS Resolve actual family/modification/history settings.
% Explicit FAMILY-[N/E/R-]BF/AF IDs override the legacy cfg.history.
% Bare legacy names remain supported and retain their saved display IDs.
methods=reshape(cellstr(string(cfg.methods)),1,[]);
assert(~isempty(methods),'Configure at least one method.');
if ~isfield(cfg,'history'), cfg.history='BF'; end
% Older manifests predate this flag and used the periodic safeguard.
% New experiment configurations set false explicitly in rr2_config.
if ~isfield(cfg,'halpern_safeguard'), cfg.halpern_safeguard=true; end
v=cfg.halpern_safeguard;
assert((islogical(v) || isnumeric(v)) && isreal(v) && isscalar(v) && ...
    isfinite(v) && any(v==[0,1]),'halpern_safeguard must be scalar true or false.');
cfg.halpern_safeguard=logical(v);
specs=r4_method_specs(methods,cfg.history);
if isfield(cfg,'gamma_rule')
    assert(strcmp(char(cfg.gamma_rule),'previous_correction_budget_v1'), ...
        'This implementation requires gamma_rule=previous_correction_budget_v1.');
elseif any([specs.is_halpern] & ~strcmp({specs.modification},'N'))
    % Explicit new E/R IDs have only this implemented meaning. Saved E/R
    % results additionally require their own modification/gamma metadata.
    cfg.gamma_rule='previous_correction_budget_v1';
end
cfg.methods={specs.id};
cfg.method_specs=specs;
end
