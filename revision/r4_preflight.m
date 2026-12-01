function report = r4_preflight(include_external)
%R4_PREFLIGHT Tiny correctness checks before starting a new KKT/N/E/R batch.
% r4_preflight(true) requires both installed real external engines.
% No publication experiment or performance measurement is run here.
if nargin<1, include_external=true; end
r4_setup();
report.smoke=r4_smoke_test(false);
% The smoke suite already checks the default block configurations, legacy
% HC aliases, stopping rules and the shared cache. Do not repeat those runs.
report.cache=report.smoke.kkt_cache;
report.stopping=report.smoke.common_stopping;
report.profiles=r4_check_profiles();
if include_external
    % Covers the two real native engines, including their accepted-point
    % callbacks, first KKT crossing and cached final-gradient paths.
    report.external=r4_check_kkt_external();
end
report.passed=true;
report.protocol='projected_kkt_relative_v1';
report.gamma_rule='previous_correction_budget_v1';
report.methods=r4_method_ids();
if ~include_external
    specs=r4_method_specs(report.methods);
    report.methods=report.methods(~[specs.is_external]);
end
fprintf('KKT/N/E/R preflight passed for %d configurations.\n',numel(report.methods));
end
