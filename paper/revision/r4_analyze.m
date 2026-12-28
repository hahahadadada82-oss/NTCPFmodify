function [summary,absolute_quality] = r4_analyze(outdir,plot_class_medians)
% Export raw quality, common-target timing, and performance profiles.
% Stage one does not run or plot the later selected-method median experiment.
% The legacy class-wide median display is available only by explicit opt-in.
% Primary target is the common online KKT tolerance. A separately named
% objective-gap profile compares the unregularized data fit, never F_xi.
% Online regularized KKT and data-fit quality answer different questions.
% The optional second output reuses this pass for the absolute-quality CSV.
% Only scalar histories and identifiers are retained across result files.
if nargin<2, plot_class_medians=false; end
assert(isscalar(plot_class_medians) && (islogical(plot_class_medians) || ...
    (isnumeric(plot_class_medians) && isreal(plot_class_medians) && any(plot_class_medians==[0,1]))), ...
    'plot_class_medians must be scalar true or false.');
r4_setup();
analysis_clock=tic;
manifest=load(fullfile(outdir,'manifest.mat'),'cfg'); cfg=manifest.cfg;
manifest_sha256=rr2_file_sha256(fullfile(outdir,'manifest.mat'));
assert(isfield(cfg,'profile_target') && any(strcmp(cfg.profile_target,{'kkt','objective_gap'})), ...
    'r4_analyze:Protocol','Use a declared KKT/N/E/R experiment configuration.');
assert(isfield(cfg,'kkt_target') && isscalar(cfg.kkt_target) && ...
    isfinite(cfg.kkt_target) && cfg.kkt_target>0,'A positive common kkt_target is required.');
legacy_history='BF'; if isfield(cfg,'history'), legacy_history=cfg.history; end
gap_metric='unregularized_data_fit_half_squared_v1';
method_specs=r4_method_specs(cfg.methods,legacy_history);
files=dir(fullfile(outdir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
assert(~isempty(files),'No saved runs in this output directory.');
runs=cell(numel(files),1); rows=struct([]); absolute_rows=struct([]);
progress_clock=tic;
fprintf('[analysis] Reading %d saved runs (%.1f MiB on disk) from %s\n', ...
    numel(files),sum([files.bytes])/1024^2,outdir);
for k=1:numel(files)
    row=struct();
    loaded=load(fullfile(files(k).folder,files(k).name),'result');
    r=loaded.result;
    resolved=r4_method_spec(r.method,legacy_history);
    assert(isfield(r,'method_modification') && strcmp(r.method_modification,resolved.modification) && ...
        isfield(r,'gamma_rule') && strcmp(r.gamma_rule,resolved.gamma_rule), ...
        'Saved N/E/R identity or gamma rule disagrees with the configured method: %s.',files(k).name);
    if isfield(r,'method_family') && isfield(r,'method_history')
        assert(strcmp(r.method_family,resolved.family) && strcmp(r.method_history,resolved.history), ...
            'Saved method metadata disagrees with the method ID: %s.',files(k).name);
    elseif resolved.is_halpern && ~resolved.legacy_alias
        error('r4_analyze:MethodMetadata','Explicit BF/AF result lacks execution metadata: %s.',files(k).name);
    end
    if resolved.is_halpern && isfield(cfg,'halpern_safeguard')
        expected_mode='halpern_unchecked';
        if cfg.halpern_safeguard, expected_mode='halpern_periodic_safeguard'; end
        assert(isfield(r,'halpern_safeguard') && isfield(r,'acceptance_mode') && ...
            isequal(r.halpern_safeguard,logical(cfg.halpern_safeguard)) && ...
            strcmp(r.acceptance_mode,expected_mode), ...
            'Saved Halpern acceptance mechanism disagrees with the manifest: %s.',files(k).name);
    end
    if isfield(cfg,'stopping_rule')
        assert(isfield(r,'stopping') && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
            r.stopping.tolerance==cfg.stop_tolerance, ...
            'Saved stopping criterion disagrees with the manifest: %s.',files(k).name);
        assert(~strcmp(r.status,'stopping_tolerance') || r.stopping.satisfied, ...
            'A solver was labelled converged without satisfying the common criterion.');
    end
    row.problem=r.problem_id; row.class_id=r.class_id;
    row.dataset=r.dataset; row.start=r.start; row.method=r.method;
    row.method_family=resolved.family; row.method_history=resolved.history;
    row.method_modification=resolved.modification; row.gamma_rule=resolved.gamma_rule;
    row.halpern_safeguard=NaN; row.acceptance_mode='legacy_unspecified';
    if isfield(r,'halpern_safeguard'), row.halpern_safeguard=double(r.halpern_safeguard); end
    if isfield(r,'acceptance_mode'), row.acceptance_mode=r.acceptance_mode; end
    row.runtime=r.runtime;
    row.f_data=r.metrics.fit; row.F_xi=r.metrics.objective;
    row.objective=row.F_xi; % legacy audit alias; quality comparisons use f_data
    row.finite=r.metrics.finite; row.feasible=r.metrics.nonnegative;
    row.kkt_target=cfg.kkt_target;
    row.kkt_target_satisfied=row.finite && row.feasible && ...
        isfinite(r.metrics.kkt_rel) && r.metrics.kkt_rel<=cfg.kkt_target;
    row.budget_overrun=max(0,r.runtime-cfg.max_time);
    assert(isfield(r.trace,'fit') && numel(r.trace.fit)==numel(r.trace.t), ...
        'r4_analyze:DataFitTrace','A recorded unregularized trace.fit is required: %s.',files(k).name);
    available=find(accepted_within_budget(r.trace,cfg.max_time) & ...
        isfinite(r.trace.fit(:)) & r.trace.fit(:)>=0);
    if isempty(available), row.f_data_best_within_budget=NaN;
    else, row.f_data_best_within_budget=min(r.trace.fit(available)); end
    available=find(accepted_within_budget(r.trace,cfg.max_time) & isfinite(r.trace.F(:)));
    if isempty(available), row.F_xi_best_within_budget=NaN;
    else, row.F_xi_best_within_budget=min(r.trace.F(available)); end
    row.objective_within_budget=row.F_xi_best_within_budget; % legacy regularized audit alias
    row.relative_reconstruction_error=r.metrics.relerr;
    row.projected_gradient_relative=r.metrics.kkt_rel;
    row.projected_gradient_absolute=r.metrics.kkt_abs;
    row.factor_direction_error=r.factor_recovery.direction_error;
    row.factor_weight_error=r.factor_recovery.weight_error;
    row.factor_directions_defined=r.factor_recovery.no_zero_columns;
    row.noiseless_fit_success=all(r.spec.noise_levels==0) && r.metrics.relerr<=cfg.recovery_threshold;
    row.checks=detail(r,'num_checks',NaN);
    row.rollbacks=detail(r,'num_rollbacks',NaN);
    row.coefficient_fallbacks=detail(r,'coefficient_fallbacks',NaN);
    row.coefficient_calls=detail(r,'coefficient_calls',NaN);
    row.gamma_nonzero_calls=detail(r,'gamma_nonzero_calls',NaN);
    row.gamma_max=detail(r,'gamma_max',NaN);
    row.gamma_mean=detail(r,'gamma_mean',NaN);
    row.adjustment_norm_max=detail(r,'adjustment_norm_max',NaN);
    row.kkt_mttkrp=detail(r,'kkt_mttkrp',NaN);
    row.reused_mttkrp=detail(r,'reused_mttkrp',NaN);
    row.reference_seconds=detail(r,'reference_time',NaN);
    row.safeguard_seconds=detail(r,'safeguard_time',NaN);
    row.direct_reconstructions=detail(r,'direct_reconstructions',NaN);
    row.mttkrp=workvalue(r,'mttkrp',NaN);
    row.objective_evaluations=workvalue(r,'function_evaluations',NaN);
    row.operation_counts_complete=detail(r,'operation_counts_complete',false);
    row.status=r.status;
    row.stopping_rule='legacy_unspecified'; row.stop_tolerance=NaN;
    row.stopping_value=NaN; row.stopping_satisfied=false;
    if isfield(r,'stopping')
        row.stopping_rule=r.stopping.rule; row.stop_tolerance=r.stopping.tolerance;
        row.stopping_value=r.stopping.relative_residual; row.stopping_satisfied=r.stopping.satisfied;
    end
    if k==1
        rows=repmat(row,numel(files),1);
    else
        rows(k,1)=row;
    end
    absolute_row=rr2_absolute_row(r,cfg,outdir);
    if k==1
        absolute_rows=repmat(absolute_row,numel(files),1);
    else
        absolute_rows(k,1)=absolute_row;
    end
    % Factors, initial points, solver internals and duplicate diagnostics
    % are needed neither by the profiles nor by the optional median plot.
    minimal=struct('problem_id',r.problem_id,'method',r.method, ...
        'class_id',r.class_id,'spec',struct('noise_levels',r.spec.noise_levels));
    keep_trace={'t','fit','kkt_rel','is_accepted'};
    minimal.trace=rmfield(r.trace,setdiff(fieldnames(r.trace),keep_trace));
    runs{k}=minimal;
    clear loaded r;
    if k==1 || mod(k,100)==0 || k==numel(files) || toc(progress_clock)>=5
        fprintf('[analysis] Read %d/%d runs (%.1f s).\n',k,numel(files),toc(analysis_clock));
        progress_clock=tic;
    end
end
summary=struct2table(rows);
absolute_quality=struct2table(absolute_rows);
absolute_quality.Properties.UserData=struct('source_directory',outdir, ...
    'manifest_sha256',manifest_sha256, ...
    'run_files',struct('name',{files.name},'bytes',num2cell([files.bytes]), ...
    'datenum',num2cell([files.datenum])));
clear rows absolute_rows;
writetable(summary,fullfile(outdir,'quality_by_run.csv'));
fprintf('[analysis] Building paired targets and summary tables.\n');
methods=cfg.methods;
ids=unique(cellfun(@(r) r.problem_id,runs,'UniformOutput',false));
complete=false(size(ids)); missing=struct([]);
for p=1:numel(ids)
    group=find(cellfun(@(r) strcmp(r.problem_id,ids{p}),runs));
    found=cellfun(@(r) r.method,runs(group),'UniformOutput',false);
    absent=setdiff(methods,found);
    assert(numel(unique(found))==numel(found),'Duplicate solver run for %s.',ids{p});
    complete(p)=isempty(absent) && numel(found)==numel(methods);
    if ~complete(p)
        m=numel(missing)+1;
        missing(m).problem=ids{p};
        missing(m).missing_methods=strjoin(absent,',');
    end
end
coverage.expected_problems=numel(cfg.cases)*cfg.datasets*cfg.starts;
coverage.complete_paired_problems=sum(complete);
coverage.incomplete_started_problems=sum(~complete);
coverage.not_started_problems=coverage.expected_problems-numel(ids);
coverage.formal_batch_complete=coverage.complete_paired_problems==coverage.expected_problems;
save(fullfile(outdir,'analysis_coverage.mat'),'coverage','missing');
if ~isempty(missing)
    writetable(struct2table(missing),fullfile(outdir,'incomplete_pairs.csv'));
end
if ~coverage.formal_batch_complete
    warning('r4_analyze:IncompleteBatch', ...
        'Preliminary analysis: %d of %d complete paired problems; missing jobs are not solver failures.', ...
        coverage.complete_paired_problems,coverage.expected_problems);
end
ids=ids(complete);
assert(~isempty(ids),'No complete paired groups yet; raw quality table was saved.');
keep=cellfun(@(r) any(strcmp(ids,r.problem_id)),runs);
runs=runs(keep);
paired_summary=summary(keep,:);
gap_costs=Inf(numel(ids),numel(methods));
targets=NaN(numel(ids),1); best=NaN(numel(ids),1);
initial_gap=NaN(numel(ids),1); no_observed_progress=false(numel(ids),1);
for p=1:numel(ids)
    group=find(cellfun(@(r) strcmp(r.problem_id,ids{p}),runs));
    values=[]; f0=[];
    for k=reshape(group,1,[])
        valid=accepted_within_budget(runs{k}.trace,cfg.max_time) & ...
            isfinite(runs{k}.trace.fit(:)) & runs{k}.trace.fit(:)>=0;
        values=[values,reshape(runs{k}.trace.fit(valid),1,[])]; %#ok<AGROW>
        f0(end+1)=runs{k}.trace.fit(1); %#ok<AGROW>
    end
    values=values(isfinite(values));
    if isempty(values), continue; end
    best(p)=min(values);
    assert(max(f0)-min(f0)<=1e-9*max(1,abs(f0(1))), ...
        'Initial unregularized data fits differ between methods in %s.',ids{p});
    initial_gap(p)=f0(1)-best(p);
    if initial_gap(p)<=100*eps*max([1,abs(f0(1)),abs(best(p))])
        no_observed_progress(p)=true;
        % The best-observed gap has no meaningful reduction target here.
        % Do not convert all returned initial points into zero-time wins.
        continue;
    end
    targets(p)=best(p)+cfg.gap_fraction*max(f0(1)-best(p),1e-14);
    for k=reshape(group,1,[])
        s=find(strcmp(methods,runs{k}.method),1);
        if isempty(s), continue; end
        t=runs{k}.trace.t(:); fit=runs{k}.trace.fit(:);
        valid=accepted_within_budget(runs{k}.trace,cfg.max_time);
        hit=find(valid & isfinite(fit) & fit>=0 & fit<=targets(p),1);
        if ~isempty(hit), gap_costs(p,s)=t(hit); end
    end
end
gap_profile=struct('ids',{ids},'methods',{methods},'costs',gap_costs, ...
    'targets',targets,'best',best,'initial_gap',initial_gap, ...
    'no_observed_progress',no_observed_progress,'method_specs',method_specs, ...
    'profile_target','objective_gap','target_tolerance',cfg.gap_fraction, ...
    'gap_metric',gap_metric,'gap_source','trace.fit','kkt_objective','regularized_F_xi', ...
    'stopping_rule',cfg.stopping_rule,'stop_tolerance',cfg.stop_tolerance, ...
    'gamma_rule',cfg.gamma_rule,'halpern_safeguard',cfg.halpern_safeguard);
kkt_profile=gap_profile;
kkt_profile.profile_target='kkt'; kkt_profile.target_tolerance=cfg.kkt_target;
kkt_profile.gap_metric='not_applicable'; kkt_profile.gap_source='not_applicable';
kkt_profile.costs=Inf(numel(ids),numel(methods));
kkt_profile.targets=cfg.kkt_target*ones(numel(ids),1);
kkt_profile.best=NaN(numel(ids),1); kkt_profile.initial_gap=NaN(numel(ids),1);
kkt_profile.no_observed_progress=false(numel(ids),1);
for k=1:numel(runs)
    r=runs{k}; p=find(strcmp(ids,r.problem_id),1); s=find(strcmp(methods,r.method),1);
    kkt_profile.costs(p,s)=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
end
write_profile(gap_profile,outdir,'objective_gap_profile','time_to_objective_gap_target.csv',legacy_history);
write_profile(kkt_profile,outdir,'kkt_profile','time_to_kkt_target.csv',legacy_history);
if strcmp(cfg.profile_target,'kkt')
    primary_basename='kkt_profile'; primary_csv='time_to_kkt_target.csv';
else
    primary_basename='objective_gap_profile'; primary_csv='time_to_objective_gap_target.csv';
end
% The primary profile is exactly one of the two profiles already exported.
% Retain its established filenames without rendering the same figure twice.
copyfile(fullfile(outdir,[primary_basename,'.mat']),fullfile(outdir,'performance_profile.mat'),'f');
copyfile(fullfile(outdir,[primary_basename,'.pdf']),fullfile(outdir,'performance_profile.pdf'),'f');
copyfile(fullfile(outdir,primary_csv),fullfile(outdir,'time_to_common_target.csv'),'f');
% Report spread as well as a median: aggregate final quality by class/method.
aggregates=struct([]); a=0;
summary=paired_summary;
classes=unique(summary.class_id);
for c=reshape(classes,1,[])
    for s=1:numel(methods)
        ix=find(summary.class_id==c & strcmp(summary.method,methods{s}));
        if isempty(ix), continue; end
        a=a+1;
        aggregates(a).class_id=c;
        aggregates(a).method=methods{s};
        aggregates(a).n=numel(ix);
        fit=summary.f_data(ix);
        aggregates(a).f_data_best=percentile(fit,0);
        aggregates(a).f_data_q25=percentile(fit,0.25);
        aggregates(a).f_data_median=percentile(fit,0.5);
        aggregates(a).f_data_q75=percentile(fit,0.75);
        aggregates(a).f_data_worst=percentile(fit,1);
        aggregates(a).f_data_finite_count=sum(isfinite(fit));
        aggregates(a).finite_feasible_count=sum(summary.finite(ix) & summary.feasible(ix));
        aggregates(a).kkt_target_success_fraction=mean(summary.kkt_target_satisfied(ix));
        v=summary.relative_reconstruction_error(ix);
        aggregates(a).relerr_best=min(v);
        aggregates(a).relerr_q25=percentile(v,0.25);
        aggregates(a).relerr_median=median(v);
        aggregates(a).relerr_q75=percentile(v,0.75);
        aggregates(a).kkt_median=median(summary.projected_gradient_relative(ix));
        aggregates(a).factor_direction_median=percentile(summary.factor_direction_error(ix),0.5);
        aggregates(a).factor_weight_median=percentile(summary.factor_weight_error(ix),0.5);
        aggregates(a).factor_direction_valid_fraction=mean(summary.factor_directions_defined(ix));
        aggregates(a).runtime_median=median(summary.runtime(ix));
        noiseless=cellfun(@(r) r.class_id==c && all(r.spec.noise_levels==0),runs);
        if any(noiseless)
            aggregates(a).noiseless_fit_success_fraction=mean(summary.noiseless_fit_success(ix));
        else
            aggregates(a).noiseless_fit_success_fraction=NaN;
        end
    end
    if plot_class_medians, median_plot(runs,methods,c,cfg,outdir); end
end
writetable(struct2table(aggregates),fullfile(outdir,'quality_summary.csv'));
fprintf('[analysis] Wrote quality tables and profiles to %s (%.1f s).\n',outdir,toc(analysis_clock));
end

function median_plot(runs,methods,class_id,cfg,outdir)
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,20,13]);
ax=axes(fig); hold(ax,'on');
legacy_history='BF'; if isfield(cfg,'history'), legacy_history=cfg.history; end
allclass=find(cellfun(@(r) r.class_id==class_id,runs));
histories=cellfun(@(r)r.trace,runs,'UniformOutput',false);
gridt=rr2_time_grid(histories,allclass,cfg.max_time);
for s=1:numel(methods)
    selected=allclass(cellfun(@(r) strcmp(r.method,methods{s}),runs(allclass)));
    curves=NaN(numel(selected),numel(gridt));
    for j=1:numel(selected)
        r=runs{selected(j)};
        peer=allclass(cellfun(@(q) strcmp(q.problem_id,r.problem_id),runs(allclass)));
        b=Inf;
        for k=reshape(peer,1,[])
            eligible=accepted_within_budget(runs{k}.trace,cfg.max_time) & ...
                isfinite(runs{k}.trace.fit(:)) & runs{k}.trace.fit(:)>=0;
            if any(eligible), b=min(b,min(runs{k}.trace.fit(eligible))); end
        end
        denom=max(r.trace.fit(1)-b,1e-14);
        if ~isfinite(b), continue; end
        eligible=accepted_within_budget(r.trace,cfg.max_time) & ...
            isfinite(r.trace.fit(:)) & r.trace.fit(:)>=0;
        tv=r.trace.t(eligible); fv=r.trace.fit(eligible);
        [t,ia]=unique(tv,'last');
        v=max(0,(fv(ia)-b)/denom);
        if r.trace.fit(1)-b<=100*eps*max([1,abs(r.trace.fit(1)),abs(b)])
            v=ones(size(v)); % no-observed-progress convention on recorded support only
        end
        v=cummin(v); % explicitly plot best observed accepted point
        if numel(t)==1
            curves(j,gridt==t(1))=v(1);
        elseif numel(t)>1
            curves(j,:)=interp1(t,v,gridt,'previous',NaN);
        end
    end
    if isempty(selected), continue; end
    med=NaN(1,numel(gridt)); q1=med; q3=med;
    for j=1:numel(med)
        med(j)=percentile(curves(:,j),0.5);
        q1(j)=percentile(curves(:,j),0.25); q3(j)=percentile(curves(:,j),0.75);
    end
    floorvalue=1e-14;
    style=r4_method_style(methods{s},legacy_history);
    fill(ax,[gridt,fliplr(gridt)],[max(q1,floorvalue),fliplr(max(q3,floorvalue))], ...
        style.color,'FaceAlpha',0.07,'EdgeColor','none','HandleVisibility','off');
    plot(ax,gridt,max(med,floorvalue),'LineWidth',1.6,'Color',style.color, ...
        'LineStyle',style.line_style, ...
        'DisplayName',style.label);
end
set(ax,'YScale','log','FontSize',10); grid(ax,'on');
xlabel(ax,'Elapsed time (s)'); ylabel(ax,'Normalized unregularized data-fit gap');
legend(ax,'show','Location','southoutside','NumColumns',min(4,numel(methods)), ...
    'FontSize',9,'Interpreter','none');
title(ax,sprintf('Class %d: median and interquartile range',class_id));
print(fig,fullfile(outdir,sprintf('class_%02d_median_gap.pdf',class_id)),'-dpdf','-bestfit');
close(fig);
end

function valid=accepted_within_budget(trace,time_budget)
t=trace.t(:); accepted=true(size(t));
if isfield(trace,'is_accepted'), accepted=trace.is_accepted(:)==1; end
assert(numel(accepted)==numel(t),'Accepted-point flags and times differ.');
valid=accepted & isfinite(t) & t>=0 & t<=time_budget;
end

function value=detail(r,name,fallback)
value=fallback;
if isfield(r,'details') && isfield(r.details,name), value=r.details.(name); end
end

function value=workvalue(r,name,fallback)
value=fallback;
if isfield(r,'work') && isfield(r.work,name), value=r.work.(name); end
end

function q=percentile(v,p)
v=sort(v(isfinite(v)));
if isempty(v), q=NaN; return; end
x=1+(numel(v)-1)*p; lo=floor(x); hi=ceil(x);
q=v(lo)+(x-lo)*(v(hi)-v(lo));
end

function write_profile(profile,outdir,basename,csvname,legacy_history)
fprintf('[analysis] Exporting %s tables and PDF.\n',basename);
[profile.tau,profile.rho,profile.ratios]=r4_performance_profile(profile.costs);
profile.success_definition='First online accepted-point target hit within the common wall-clock budget; no hit is Inf.';
if strcmp(profile.profile_target,'objective_gap')
    profile.success_definition=[ ...
        'First online accepted-point unregularized data-fit gap target hit within the common wall-clock budget; ', ...
        'trace.fit is half the squared data residual, never trace.F or offline fit_direct. No hit is Inf; ', ...
        'the best-observed reference is not a certified optimum.'];
end
save(fullfile(outdir,[basename,'.mat']),'-struct','profile');
tab=array2table(profile.costs,'VariableNames',matlab.lang.makeValidName(profile.methods));
tab.problem=profile.ids; tab.target=profile.targets;
tab.initial_gap=profile.initial_gap; tab.no_observed_progress=profile.no_observed_progress;
tab.gap_metric=repmat({profile.gap_metric},height(tab),1);
tab.gap_source=repmat({profile.gap_source},height(tab),1);
writetable(tab,fullfile(outdir,csvname));
figure_height=14+0.35*max(0,numel(profile.methods)-12);
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,22,figure_height]);
ax=axes(fig); hold(ax,'on');
for s=1:numel(profile.methods)
    style=r4_method_style(profile.methods{s},legacy_history);
    plot(ax,NaN,NaN,'Color',style.color,'LineStyle',style.line_style, ...
        'Marker',style.marker,'LineWidth',1.6,'DisplayName',style.label);
    stairs(ax,profile.tau,profile.rho(:,s),'LineWidth',1.6, ...
        'Color',style.color,'LineStyle',style.line_style,'HandleVisibility','off');
    markers=unique(round(linspace(1,numel(profile.tau),min(10,numel(profile.tau)))));
    plot(ax,profile.tau(markers),profile.rho(markers,s),'LineStyle','none', ...
        'Marker',style.marker,'Color',style.color,'MarkerSize',4,'HandleVisibility','off');
end
set(ax,'XScale','log','FontSize',10); grid(ax,'on'); ylim(ax,[0,1.02]);
xlabel(ax,'Time ratio \tau');
if strcmp(profile.profile_target,'kkt')
    ylabel(ax,'Fraction reaching the common regularized KKT tolerance');
    title(ax,sprintf('KKT <= %.0e; %d complete paired problems', ...
        profile.target_tolerance,numel(profile.ids)));
else
    ylabel(ax,'Fraction reaching the best-observed data-fit gap target');
    title(ax,sprintf('Unregularized data-fit gap fraction %.0e; %d complete paired problems', ...
        profile.target_tolerance,numel(profile.ids)));
end
legend(ax,'show','Location','southoutside','NumColumns',min(4,numel(profile.methods)), ...
    'FontSize',9,'Interpreter','none');
exportgraphics(fig,fullfile(outdir,[basename,'.pdf']),'ContentType','vector');
close(fig);
end
