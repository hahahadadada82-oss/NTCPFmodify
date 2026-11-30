function summary = r4_analyze(outdir,plot_class_medians)
% Export raw quality, common-target timing, and performance profiles.
% Stage one does not run or plot the later selected-method median experiment.
% The legacy class-wide median display is available only by explicit opt-in.
% Last available iterate is held after native termination (explicitly stated
% in figure captions); this is not an assertion that the solver kept running.
if nargin<2, plot_class_medians=false; end
assert(isscalar(plot_class_medians) && (islogical(plot_class_medians) || ...
    (isnumeric(plot_class_medians) && isreal(plot_class_medians) && any(plot_class_medians==[0,1]))), ...
    'plot_class_medians must be scalar true or false.');
r4_setup();
manifest=load(fullfile(outdir,'manifest.mat'),'cfg'); cfg=manifest.cfg;
legacy_history='BF'; if isfield(cfg,'history'), legacy_history=cfg.history; end
method_specs=r4_method_specs(cfg.methods,legacy_history);
files=dir(fullfile(outdir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
assert(~isempty(files),'No saved runs in this output directory.');
runs=cell(numel(files),1); rows=struct([]);
for k=1:numel(files)
    loaded=load(fullfile(files(k).folder,files(k).name),'result');
    r=loaded.result; runs{k}=r;
    resolved=r4_method_spec(r.method,legacy_history);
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
    row.halpern_safeguard=NaN; row.acceptance_mode='legacy_unspecified';
    if isfield(r,'halpern_safeguard'), row.halpern_safeguard=double(r.halpern_safeguard); end
    if isfield(r,'acceptance_mode'), row.acceptance_mode=r.acceptance_mode; end
    row.runtime=r.runtime; row.objective=r.metrics.objective;
    row.budget_overrun=max(0,r.runtime-cfg.max_time);
    available=find(r.trace.t<=cfg.max_time & isfinite(r.trace.F));
    if isempty(available), row.objective_within_budget=NaN;
    else, row.objective_within_budget=min(r.trace.F(available)); end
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
        row.stopping_value=r.stopping.max_change; row.stopping_satisfied=r.stopping.satisfied;
    end
    rows(k)=row; %#ok<AGROW>
end
summary=struct2table(rows);
writetable(summary,fullfile(outdir,'quality_by_run.csv'));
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
costs=Inf(numel(ids),numel(methods));
targets=NaN(numel(ids),1); best=NaN(numel(ids),1);
initial_gap=NaN(numel(ids),1); no_observed_progress=false(numel(ids),1);
for p=1:numel(ids)
    group=find(cellfun(@(r) strcmp(r.problem_id,ids{p}),runs));
    values=[]; f0=[];
    for k=reshape(group,1,[])
        valid=runs{k}.trace.t<=cfg.max_time;
        values=[values,reshape(runs{k}.trace.F(valid),1,[])]; %#ok<AGROW>
        f0(end+1)=runs{k}.trace.F(1); %#ok<AGROW>
    end
    values=values(isfinite(values));
    if isempty(values), continue; end
    best(p)=min(values);
    assert(max(f0)-min(f0)<=1e-9*max(1,abs(f0(1))), ...
        'Initial objectives differ between methods in %s.',ids{p});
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
        t=runs{k}.trace.t; F=runs{k}.trace.F;
        hit=find(isfinite(F) & F<=targets(p) & t<=cfg.max_time,1);
        if ~isempty(hit), costs(p,s)=t(hit); end
    end
end
[tau,rho,ratios]=r4_performance_profile(costs);
save(fullfile(outdir,'performance_profile.mat'),'ids','methods','costs', ...
    'targets','best','initial_gap','no_observed_progress','tau','rho','ratios','method_specs');
costtable=array2table(costs,'VariableNames',matlab.lang.makeValidName(methods));
costtable.problem=ids;
costtable.target=targets;
costtable.initial_gap=initial_gap;
costtable.no_observed_progress=no_observed_progress;
writetable(costtable,fullfile(outdir,'time_to_common_target.csv'));
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,20,13]);
ax=axes(fig); hold(ax,'on');
for s=1:numel(methods)
    style=r4_method_style(methods{s},legacy_history);
    stairs(ax,tau,rho(:,s),'LineWidth',1.6,'Color',style.color,'LineStyle',style.line_style);
end
set(ax,'XScale','log','FontSize',10); grid(ax,'on'); ylim(ax,[0,1.02]);
xlabel(ax,'Time ratio \tau'); ylabel(ax,'Fraction reaching the common target');
legend(ax,methods,'Location','southoutside','NumColumns',min(4,numel(methods)), ...
    'FontSize',9,'Interpreter','none');
title(ax,sprintf('Target %.0e; %d complete paired problems',cfg.gap_fraction,numel(ids)));
print(fig,fullfile(outdir,'performance_profile.pdf'),'-dpdf','-bestfit'); close(fig);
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
fprintf('Wrote quality tables and profiles to %s\n',outdir);
end

function median_plot(runs,methods,class_id,cfg,outdir)
gridt=linspace(0,cfg.max_time,301);
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,20,13]);
ax=axes(fig); hold(ax,'on');
legacy_history='BF'; if isfield(cfg,'history'), legacy_history=cfg.history; end
allclass=find(cellfun(@(r) r.class_id==class_id,runs));
for s=1:numel(methods)
    selected=allclass(cellfun(@(r) strcmp(r.method,methods{s}),runs(allclass)));
    curves=NaN(numel(selected),numel(gridt));
    for j=1:numel(selected)
        r=runs{selected(j)};
        peer=allclass(cellfun(@(q) strcmp(q.problem_id,r.problem_id),runs(allclass)));
        b=Inf;
        for k=reshape(peer,1,[])
            eligible=runs{k}.trace.t<=cfg.max_time & isfinite(runs{k}.trace.F);
            if any(eligible), b=min(b,min(runs{k}.trace.F(eligible))); end
        end
        denom=max(r.trace.F(1)-b,1e-14);
        if r.trace.F(1)-b<=100*eps*max([1,abs(r.trace.F(1)),abs(b)])
            curves(j,:)=1; % explicit no-observed-progress convention
            continue;
        end
        eligible=r.trace.t<=cfg.max_time & isfinite(r.trace.F);
        tv=r.trace.t(eligible); fv=r.trace.F(eligible);
        [t,ia]=unique(tv,'last');
        v=max(0,(fv(ia)-b)/denom);
        v=cummin(v); % explicitly plot best observed accepted checkpoint
        if numel(t)==1
            curves(j,:)=v(1);
        else
            curves(j,:)=interp1(t,v,gridt,'previous',NaN);
            curves(j,gridt<t(1))=v(1);
            curves(j,gridt>t(end))=v(end);
        end
    end
    if isempty(selected), continue; end
    med=median(curves,1); q1=zeros(size(med)); q3=q1;
    for j=1:numel(med)
        q1(j)=percentile(curves(:,j),0.25); q3(j)=percentile(curves(:,j),0.75);
    end
    floorvalue=1e-14;
    style=r4_method_style(methods{s},legacy_history);
    fill(ax,[gridt,fliplr(gridt)],[max(q1,floorvalue),fliplr(max(q3,floorvalue))], ...
        style.color,'FaceAlpha',0.07,'EdgeColor','none','HandleVisibility','off');
    plot(ax,gridt,max(med,floorvalue),'LineWidth',1.6,'Color',style.color, ...
        'LineStyle',style.line_style, ...
        'DisplayName',methods{s});
end
set(ax,'YScale','log','FontSize',10); grid(ax,'on');
xlabel(ax,'Elapsed time (s)'); ylabel(ax,'Normalized gap to best observed reference');
legend(ax,'show','Location','southoutside','NumColumns',min(4,numel(methods)), ...
    'FontSize',9,'Interpreter','none');
title(ax,sprintf('Class %d: median and interquartile range',class_id));
print(fig,fullfile(outdir,sprintf('class_%02d_median_gap.pdf',class_id)),'-dpdf','-bestfit');
close(fig);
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
