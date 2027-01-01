function report = r4a_analyze(outdir)
%R4A_ANALYZE Paired base-versus-H comparisons without choosing a best variant.
% Timing targets use ONLINE accepted points within the common time budget.
% Raw data fit is unregularized; KKT and solver acceptance use F_xi.
r4a_setup();
M=load(fullfile(outdir,'manifest.mat'),'cfg'); cfg=M.cfg;
window_enabled=isfield(cfg,'halpern_safeguard') && cfg.halpern_safeguard;
configured_reference='native'; % Historical manifests had only native references.
if isfield(cfg,'window_reference'), configured_reference=cfg.window_reference; end
methods=cfg.methods;
files=dir(fullfile(outdir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
assert(~isempty(files),'No completed solver files in %s.',outdir);
rows=repmat(row_template(),numel(files),1);
guard_rows=repmat(r4a_safeguard_row(),numel(files),1);
runs=cell(numel(files),1);
fprintf('[paired analysis] Reading %d compact result files.\n',numel(files));
clock=tic;
for k=1:numel(files)
    loaded=load(fullfile(files(k).folder,files(k).name),'result'); r=loaded.result;
    spec=r4a_method_spec(r.method);
    assert(any(strcmp(methods,spec.id)) && strcmp(spec.base_method,r.base_method), ...
        'Saved method is inconsistent with the manifest.');
    guarded=window_enabled && spec.is_halpern;
    mode='always'; if guarded, mode='periodic_window'; end
    reference_mode='none';
    if guarded
        reference_mode=configured_reference;
        if strcmp(spec.base_method,'AHALS'), reference_mode='exact_column_scan'; end
    end
    if guarded
        assert(isfield(r,'halpern_safeguard') && r.halpern_safeguard && ...
            isfield(r,'acceptance_mode') && strcmp(r.acceptance_mode,mode) && ...
            isfield(r,'details') && isfield(r.details,'check_interval') && ...
            r.details.check_interval==cfg.check_interval, ...
            'R4A:AnalysisWindow','Saved window policy differs from the manifest.');
        if strcmp(reference_mode,'certified_pg')
            assert(isfield(r,'window_reference') && strcmp(r.window_reference,reference_mode) && ...
                isfield(r.details,'window_reference') && strcmp(r.details.window_reference,reference_mode) && ...
                isfield(r.details,'window_history') && ...
                isfield(r.details.window_history,'reference_certified') && ...
                numel(r.details.window_history.reference_certified)==r.details.num_checks && ...
                all(r.details.window_history.reference_certified), ...
                'R4A:AnalysisWindow','A certified run lacks its completed-checkpoint certificates.');
        end
    else
        assert(~isfield(r,'halpern_safeguard') || ~r.halpern_safeguard, ...
            'R4A:AnalysisWindow','An unchecked method has a saved window safeguard.');
        assert(~isfield(r,'acceptance_mode') || strcmp(r.acceptance_mode,mode), ...
            'R4A:AnalysisWindow','Saved acceptance mode differs from the manifest.');
    end
    assert(~isfield(r,'window_reference') || strcmp(r.window_reference,reference_mode), ...
        'R4A:AnalysisWindow','Saved reference policy differs from the manifest.');
    assert(isfield(r,'stopping') && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
        r.stopping.tolerance==cfg.stop_tolerance,'Saved stopping rule differs from the manifest.');
    assert(all(isfield(r.trace,{'t','iter','fit','F','kkt_rel','is_accepted'})), ...
        'A timed accepted-point scalar trace is required.');
    t=r.trace.t(:); fit=r.trace.fit(:); values=r.trace.kkt_rel(:);
    valid=eligible(r.trace,cfg.max_time);
    assert(numel(t)==numel(fit) && numel(t)==numel(values),'Trace lengths differ.');
    row=row_template();
    row.problem=r.problem_id; row.dataset=r.dataset; row.start=r.start;
    row.method=spec.id; row.base_method=spec.base_method;
    row.halpern_method=spec.halpern_method; row.status=r.status;
    row.halpern_safeguard=guarded; row.acceptance_mode=mode;
    row.window_reference=reference_mode;
    if guarded, row.check_interval=cfg.check_interval; end
    row.runtime=r.runtime; row.budget_overrun=max(0,r.runtime-cfg.max_time);
    [row.time_to_kkt,hit]=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
    row.kkt_success=isfinite(row.time_to_kkt);
    if ~isempty(hit), row.iterations_to_kkt=r.trace.iter(hit); end
    finite_fit=valid & isfinite(fit) & fit>=0;
    last=find(valid,1,'last'); best=find(finite_fit);
    if ~isempty(last)
        row.last_record_time=t(last);
        row.f_data_last_within_budget=fit(last);
        row.F_xi_last_within_budget=r.trace.F(last);
        row.kkt_last_within_budget=values(last);
        row.iterations_within_budget=r.trace.iter(last);
        if isfinite(fit(last)) && fit(last)>=0
            row.relative_residual_within_budget=sqrt(2*fit(last)/max(r.normY2,realmin));
        end
    end
    row.noiseless_fit_success_in_budget=all(cfg.cases.noise_levels==0) && ...
        isfinite(row.relative_residual_within_budget) && ...
        row.relative_residual_within_budget<=cfg.recovery_threshold;
    if ~isempty(best), row.f_data_best_within_budget=min(fit(best)); end
    row.f_data_terminal=r.metrics.fit; row.F_xi_terminal=r.metrics.objective;
    row.kkt_terminal=r.metrics.kkt_rel;
    row.relative_residual_terminal=r.metrics.relerr;
    row.terminal_finite=r.metrics.finite; row.terminal_feasible=r.metrics.nonnegative;
    % A terminal factor vector may lie beyond the wall-clock budget. Only
    % explicitly aligned in-budget factor diagnostics enter quality plots.
    if isfield(r,'factor_recovery_endpoint')
        row.factor_recovery_endpoint=char(r.factor_recovery_endpoint);
    else
        row.factor_recovery_endpoint='legacy_terminal_unverified';
    end
    if strcmp(row.factor_recovery_endpoint,'last_in_budget') && ...
            isfield(r,'budget_endpoint') && r.budget_endpoint.valid && ...
            isfield(r,'factor_recovery')
        endpoint=r.budget_endpoint;
        assert(~isempty(last) && endpoint.trace_index==last && ...
            isequaln(endpoint.time,t(last)) && ...
            isequaln(endpoint.iteration,r.trace.iter(last)) && ...
            isequaln([endpoint.fit,endpoint.F,endpoint.kkt_rel], ...
                [fit(last),r.trace.F(last),values(last)]), ...
            'R4A:QualityEndpoint','Factor recovery and scalar quality refer to different endpoints.');
        row.factor_direction_error=r.factor_recovery.direction_error;
        row.factor_weight_error=r.factor_recovery.weight_error;
        row.factor_recovery_available=true;
        if isfield(r.factor_recovery,'no_zero_columns')
            row.factor_no_zero_columns=logical(r.factor_recovery.no_zero_columns);
        end
    end
    row.objective_evaluations=number(r,'work','function_evaluations');
    row.gradient_evaluations=number(r,'work','gradient_evaluations');
    row.mttkrp=number(r,'work','mttkrp');
    row.halpern_calls=number(r,'work','halpern_calls');
    row.coefficient_fallbacks=number(r,'work','coefficient_fallbacks');
    row.window_checks=number(r,'work','window_checks');
    row.window_rejections=number(r,'work','window_rejections');
    row.window_reference_reuses=number(r,'work','window_reference_reuses');
    row.reference_certifications=number(r,'work','reference_certifications');
    row.reference_pg_evaluations=number(r,'work','reference_pg_evaluations');
    row.reference_backtracks=number(r,'work','reference_backtracks');
    row.reference_pg_fallbacks=number(r,'work','reference_pg_fallbacks');
    row.reference_native_certified=number(r,'work','reference_native_certified');
    row.native_iterations=number(r,'work','native_iterations');
    row.native_recovery_entries=number(r,'work','native_recovery_entries');
    row.recovery_checkpoints=number(r,'work','recovery_checkpoints');
    if isfield(r,'details') && isfield(r.details,'native_exit_reason')
        row.native_exit_reason=r.details.native_exit_reason;
    end
    rows(k)=row;
    guard_rows(k)=r4a_safeguard_row(r,cfg.max_time,cfg.kkt_target);
    runs{k}=struct('problem_id',r.problem_id,'method',spec.id,'trace', ...
        struct('t',t,'iter',r.trace.iter(:),'fit',fit,'kkt_rel',values, ...
        'is_accepted',r.trace.is_accepted(:)));
    clear r loaded;
    if k==numel(files) || mod(k,100)==0
        fprintf('[paired analysis] Read %d/%d (%.1f s).\n',k,numel(files),toc(clock));
    end
end
quality=struct2table(rows);
writetable(quality,fullfile(outdir,'quality_by_run.csv'));
guard_report=r4a_safeguard_report(outdir,guard_rows);
ids=unique(quality.problem);
complete=false(size(ids));
for p=1:numel(ids)
    selected=strcmp(quality.problem,ids{p}); found=quality.method(selected);
    assert(numel(unique(found))==numel(found),'Duplicate results for %s.',ids{p});
    complete(p)=numel(found)==numel(methods) && all(ismember(methods,found));
end
coverage=struct('expected_pairs',cfg.datasets*cfg.starts, ...
    'complete_pairs',sum(complete),'incomplete_started_pairs',sum(~complete), ...
    'not_started_pairs',cfg.datasets*cfg.starts-numel(ids));
save(fullfile(outdir,'analysis_coverage.mat'),'coverage','-v7');
if sum(complete)<coverage.expected_pairs
    warning('R4A:Incomplete','Preliminary analysis: %d/%d complete paired starts. Missing runs are not failures.', ...
        sum(complete),coverage.expected_pairs);
end
ids=ids(complete);
if isempty(ids)
    report=struct('quality',quality,'coverage',coverage,'safeguard',guard_report);
    fprintf('No complete paired group yet; raw quality_by_run.csv was saved.\n');
    return;
end
selected=ismember(quality.problem,ids);
quality=quality(selected,:); runs=runs(selected);
n=numel(ids); m=numel(methods);
kkt_times=Inf(n,m); gap_times=Inf(n,m);
targets=NaN(n,1); initial=NaN(n,1); best=NaN(n,1);
for p=1:n
    available=find(strcmp(quality.problem,ids{p}));
    f0=NaN(numel(available),1); observed=[];
    for j=1:numel(available)
        index=available(j); trace=runs{index}.trace;
        s=find(strcmp(methods,quality.method{index}),1);
        kkt_times(p,s)=quality.time_to_kkt(index);
        f0(j)=trace.fit(1);
        valid=eligible(trace,cfg.max_time) & isfinite(trace.fit) & trace.fit>=0;
        observed=[observed;trace.fit(valid)]; %#ok<AGROW>
    end
    assert(all(isfinite(f0)) && max(f0)-min(f0)<=1e-9*max(1,abs(f0(1))), ...
        'Initial objective values differ among paired methods in %s.',ids{p});
    initial(p)=f0(1);
    if isempty(observed), continue; end
    best(p)=min(observed);
    progress=initial(p)-best(p);
    if progress<=100*eps*max([1,abs(initial(p)),abs(best(p))]), continue; end
    targets(p)=best(p)+cfg.gap_fraction*max(progress,1e-14);
    for index=reshape(available,1,[])
        trace=runs{index}.trace; s=find(strcmp(methods,quality.method{index}),1);
        valid=eligible(trace,cfg.max_time);
        hit=find(valid & isfinite(trace.fit) & trace.fit>=0 & trace.fit<=targets(p),1);
        if ~isempty(hit), gap_times(p,s)=trace.t(hit); end
    end
end
timing_table(kkt_times,ids,methods,fullfile(outdir,'time_to_kkt_target.csv'));
timing_table(gap_times,ids,methods,fullfile(outdir,'time_to_objective_gap_target.csv'));
gap_reference=table(ids,initial,best,targets,'VariableNames', ...
    {'problem','initial_f_data','best_observed_f_data','target_f_data'});
writetable(gap_reference,fullfile(outdir,'objective_gap_reference.csv'));
paired=paired_table(quality,methods);
writetable(paired,fullfile(outdir,'paired_acceleration_summary.csv'));
aggregate=aggregate_table(quality,methods);
writetable(aggregate,fullfile(outdir,'quality_summary.csv'));
endpoint_report=r4a_endpoint_distributions(quality,methods,outdir,any(cfg.cases.noise_levels>0));
export_profile(outdir,'all_methods_kkt_profile',ids,methods,kkt_times);
policy=struct('target','First online actual accepted-point hit within the shared time budget.', ...
    'acceptance','Optional periodic acceptance compares the configured fraction of reference descent in F_xi; new runs record safeguard_decrease_fraction (default 0.1), while older runs retain their historical rule. KKT is checked at every actual point in both modes.', ...
    'reference','Guarded AHALS uses its original exact-column scan. Guarded GN/L-BFGS-B uses certified_pg; old native-only manifests retain historical semantics.', ...
    'recovery','For certified guarded GN/L-BFGS-B only, native failure can complete a window early and switch permanently to PG checkpoints; recovery time/work is included and reported separately.', ...
    'profile_denominator','all_methods profiles compare against the fastest selected method in each paired start.', ...
    'gap_reference','Best unregularized fit observed across all configured methods in this paired start; not a certified optimum.', ...
    'final_quality','Raw unregularized objective at the last accepted point within budget; noisy-case factor recovery uses the same saved point. Legacy terminal factor errors without endpoint provenance are unavailable.', ...
    'speedup','Base time / accelerated time, summarized only when both hit KKT; separate success/failure counts use all paired starts.', ...
    'selection','No variant is selected automatically; no new median experiment is run.');
report=struct('quality',quality,'paired',paired,'summary',aggregate, ...
    'coverage',coverage,'policy',policy,'endpoints',endpoint_report,'safeguard',guard_report);
save(fullfile(outdir,'allatonce_analysis.mat'),'report','gap_reference','-v7');
fprintf('Saved KKT profile data, endpoint statistics and paired acceleration summaries.\n');
end

function row=row_template()
row=struct('problem','','dataset',NaN,'start',NaN,'method','','base_method','', ...
    'halpern_method','','status','','runtime',NaN,'budget_overrun',NaN, ...
    'halpern_safeguard',false,'acceptance_mode','','check_interval',0, ...
    'window_reference','none', ...
    'time_to_kkt',Inf,'kkt_success',false,'iterations_to_kkt',NaN, ...
    'last_record_time',NaN,'iterations_within_budget',NaN, ...
    'f_data_last_within_budget',NaN,'f_data_best_within_budget',NaN, ...
    'F_xi_last_within_budget',NaN,'kkt_last_within_budget',NaN, ...
    'relative_residual_within_budget',NaN,'noiseless_fit_success_in_budget',false, ...
    'f_data_terminal',NaN, ...
    'F_xi_terminal',NaN,'kkt_terminal',NaN,'relative_residual_terminal',NaN, ...
    'terminal_finite',false,'terminal_feasible',false, ...
    'factor_direction_error',NaN,'factor_weight_error',NaN, ...
    'factor_recovery_available',false,'factor_no_zero_columns',false, ...
    'factor_recovery_endpoint','', ...
    'objective_evaluations',NaN,'gradient_evaluations',NaN,'mttkrp',NaN, ...
    'halpern_calls',NaN,'coefficient_fallbacks',NaN, ...
    'window_checks',NaN,'window_rejections',NaN,'window_reference_reuses',NaN, ...
    'reference_certifications',NaN,'reference_pg_evaluations',NaN, ...
    'reference_backtracks',NaN,'reference_pg_fallbacks',NaN,'reference_native_certified',NaN, ...
    'native_iterations',NaN,'native_recovery_entries',NaN,'recovery_checkpoints',NaN, ...
    'native_exit_reason','');
end

function valid=eligible(trace,budget)
t=trace.t(:);
valid=logical(trace.is_accepted(:)) & isfinite(t) & t>=0 & t<=budget;
end

function value=number(r,container,field)
value=NaN;
if isfield(r,container) && isfield(r.(container),field)
    candidate=r.(container).(field);
    if isnumeric(candidate) && isscalar(candidate), value=candidate; end
end
end

function result=paired_table(quality,methods)
rows=struct([]);
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    if ~spec.is_halpern, continue; end
    accelerated=quality(strcmp(quality.method,spec.id),:);
    base=quality(strcmp(quality.method,spec.base_method),:);
    [same,a,b]=intersect(accelerated.problem,base.problem,'stable');
    accelerated=accelerated(a,:); base=base(b,:);
    success_a=accelerated.kkt_success; success_b=base.kkt_success;
    both=success_a & success_b;
    ratios=base.time_to_kkt(both)./accelerated.time_to_kkt(both);
    ratios(base.time_to_kkt(both)==0 & accelerated.time_to_kkt(both)==0)=1;
    finite=isfinite(ratios) & ratios>0;
    q=quantiles(ratios(finite));
    row=struct('method',spec.id,'base_method',spec.base_method,'pairs',numel(same), ...
        'accelerated_kkt_success',sum(success_a),'base_kkt_success',sum(success_b), ...
        'both_success',sum(both),'accelerated_only_success',sum(success_a & ~success_b), ...
        'base_only_success',sum(~success_a & success_b),'neither_success',sum(~success_a & ~success_b), ...
        'finite_speedup_pairs',sum(finite),'speedup_q25',q(1), ...
        'speedup_median',q(2),'speedup_q75',q(3), ...
        'accelerated_faster_both_success',sum(ratios>1), ...
        'accelerated_slower_both_success',sum(ratios<1), ...
        'f_data_difference_median',NaN,'lower_f_data_pairs',0,'finite_f_data_pairs',0);
    delta=accelerated.f_data_last_within_budget-base.f_data_last_within_budget;
    finite=isfinite(delta);
    q=quantiles(delta(finite)); row.f_data_difference_median=q(2);
    row.lower_f_data_pairs=sum(delta(finite)<0); row.finite_f_data_pairs=sum(finite);
    if isempty(rows), rows=row; else, rows(end+1,1)=row; end %#ok<AGROW>
end
if isempty(rows)
    result=table(cell(0,1),cell(0,1),zeros(0,1), ...
        'VariableNames',{'method','base_method','pairs'});
else
    result=struct2table(rows);
end
end

function result=aggregate_table(quality,methods)
rows=struct([]);
for k=1:numel(methods)
    selected=quality(strcmp(quality.method,methods{k}),:);
    qf=quantiles(selected.f_data_last_within_budget);
    qk=quantiles(selected.kkt_last_within_budget);
    qt=quantiles(selected.time_to_kkt(selected.kkt_success));
    qu=quantiles(selected.factor_direction_error);
    qw=quantiles(selected.factor_weight_error);
    row=struct('method',methods{k},'pairs',height(selected), ...
        'kkt_success_count',sum(selected.kkt_success), ...
        'kkt_success_fraction',mean(selected.kkt_success), ...
        'noiseless_fit_success_count',sum(selected.noiseless_fit_success_in_budget), ...
        'noiseless_fit_success_fraction',mean(selected.noiseless_fit_success_in_budget), ...
        'time_to_kkt_success_q25',qt(1),'time_to_kkt_success_median',qt(2), ...
        'time_to_kkt_success_q75',qt(3), ...
        'f_data_last_q25',qf(1),'f_data_last_median',qf(2),'f_data_last_q75',qf(3), ...
        'finite_f_data_count',sum(isfinite(selected.f_data_last_within_budget)), ...
        'factor_recovery_available_count',sum(selected.factor_recovery_available), ...
        'finite_factor_direction_count',sum(isfinite(selected.factor_direction_error)), ...
        'factor_direction_q25',qu(1),'factor_direction_median',qu(2),'factor_direction_q75',qu(3), ...
        'finite_factor_weight_count',sum(isfinite(selected.factor_weight_error)), ...
        'factor_weight_q25',qw(1),'factor_weight_median',qw(2),'factor_weight_q75',qw(3), ...
        'kkt_last_q25',qk(1),'kkt_last_median',qk(2),'kkt_last_q75',qk(3));
    if isempty(rows), rows=row; else, rows(end+1,1)=row; end %#ok<AGROW>
end
result=struct2table(rows);
end

function q=quantiles(values)
values=sort(values(isfinite(values))); q=NaN(1,3);
if isempty(values), return; end
for k=1:3
    location=1+(numel(values)-1)*[0.25,0.5,0.75];
    lo=floor(location(k)); hi=ceil(location(k));
    q(k)=values(lo)+(location(k)-lo)*(values(hi)-values(lo));
end
end

function timing_table(costs,ids,methods,filename)
names=matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(methods));
tab=array2table(costs,'VariableNames',names);
tab=addvars(tab,ids,'Before',1,'NewVariableNames','problem');
writetable(tab,filename);
end

function export_profile(outdir,name,ids,methods,costs)
[tau,rho,ratios]=r4_performance_profile(costs);
success_fraction=mean(isfinite(costs),1);
policy=['All-failed problems remain in the denominator. The stored grid ends at tau=100; ', ...
    'success_fraction counts all finite hits, including ratios beyond the plotted range.'];
save(fullfile(outdir,[name,'.mat']),'tau','rho','ratios','ids','methods', ...
    'costs','success_fraction','policy','-v7');
end
