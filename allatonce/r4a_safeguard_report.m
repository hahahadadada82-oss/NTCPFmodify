function report = r4a_safeguard_report(outdir,records)
%R4A_SAFEGUARD_REPORT Actual rejection frequencies and measured check cost.
% Call with only a completed result directory to refresh this report without
% solving anything. r4a_analyze supplies rows collected during its existing
% file pass, avoiding a second pass through all saved solver files.
r4a_setup();
if nargin<2
    loaded=load(fullfile(outdir,'manifest.mat'),'cfg'); cfg=loaded.cfg;
    files=dir(fullfile(outdir,'runs','*.mat'));
    files=files(~contains({files.name},'.partial.'));
    records=repmat(r4a_safeguard_row(),numel(files),1);
    for k=1:numel(files)
        saved=load(fullfile(files(k).folder,files(k).name),'result');
        records(k)=r4a_safeguard_row(saved.result,cfg.max_time,cfg.kkt_target);
    end
end
if istable(records), runs=records; else, runs=struct2table(records); end
runs=runs(logical(runs.guarded),:);
writetable(runs,fullfile(outdir,'safeguard_by_run.csv'));
methods=unique(runs.method,'stable');
rows=repmat(summary_template(),numel(methods),1);
for k=1:numel(methods)
    selected=runs(strcmp(runs.method,methods{k}),:);
    valid=selected.counter_valid;
    checked=valid & selected.completed_checks>0;
    no_check=valid & selected.completed_checks==0;
    rejected=selected.rejected_checks(valid);
    completed=selected.completed_checks(valid);
    fractions=selected.rejection_fraction(checked);
    q=percentiles(fractions,[0.25,0.5,0.75,0.95,1]);
    time_valid=isfinite(selected.safeguard_time) & selected.safeguard_time>=0 & ...
        isfinite(selected.runtime) & selected.runtime>0;
    tq=percentiles(selected.safeguard_time_fraction(time_valid),[0.5,0.95,1]);
    row=summary_template(); row.method=methods{k}; row.runs=height(selected);
    periods=unique(selected.check_interval(isfinite(selected.check_interval)));
    if numel(periods)==1, row.check_interval=periods; end
    row.counter_valid_runs=sum(valid); row.counter_invalid_or_missing_runs=sum(~valid);
    row.checked_runs=sum(checked); row.no_completed_check_runs=sum(no_check);
    row.zero_rejection_checked_runs=sum(selected.zero_rejections_after_checks(checked));
    if any(checked)
        row.zero_rejection_checked_fraction=row.zero_rejection_checked_runs/row.checked_runs;
    end
    row.attempted_checks=sum(selected.attempted_checks(valid));
    row.completed_checks=sum(completed); row.rejected_checks=sum(rejected);
    if row.completed_checks>0
        row.pooled_rejection_fraction=row.rejected_checks/row.completed_checks;
    end
    row.run_rejection_q25=q(1); row.run_rejection_median=q(2);
    row.run_rejection_q75=q(3); row.run_rejection_p95=q(4); row.run_rejection_max=q(5);
    row.check_timing_available_runs=sum(time_valid);
    row.safeguard_time_fraction_median=tq(1);
    row.safeguard_time_fraction_p95=tq(2); row.safeguard_time_fraction_max=tq(3);
    if any(time_valid)
        row.pooled_safeguard_time_fraction=sum(selected.safeguard_time(time_valid))/ ...
            sum(selected.runtime(time_valid));
    end
    known=isfinite(selected.reference_failures);
    row.known_reference_failures=sum(selected.reference_failures(known));
    row.reference_failure_unknown_runs=sum(~known);
    known=isfinite(selected.coefficient_fallbacks);
    row.known_coefficient_fallbacks=sum(selected.coefficient_fallbacks(known));
    row.coefficient_fallback_unknown_runs=sum(~known);
    row.kkt_success_count=sum(selected.kkt_success);
    row.kkt_success_fraction=mean(selected.kkt_success);
    rows(k)=row;
end
summary=struct2table(rows);
writetable(summary,fullfile(outdir,'safeguard_summary.csv'));
policy=struct( ...
    'scope','Only actually guarded Halpern runs; counters cover actual completed decisions, including any final indivisible overrun.', ...
    'denominator','Pooled rejection fraction uses rejected/completed checks, not attempted checks or iterations.', ...
    'unchecked_runs','Not included. No simulated or counterfactual checks are counted.', ...
    'no_check_runs','Reported separately; runs ending before a completed check are not zero-rejection evidence.', ...
    'timing','safeguard_time already includes reference_time; these fields must not be added together.', ...
    'interpretation','This report does not assert that rejection is rare or that every accelerated step improves over AHALS.');
report=struct('runs',runs,'summary',summary,'policy',policy);
save(fullfile(outdir,'safeguard_report.mat'),'report','-v7');
if ~isempty(methods), draw_fractions(runs,methods,outdir); end
fprintf('[safeguard] %d actual guarded runs; wrote completed-check and timing summaries.\n',height(runs));
end

function row=summary_template()
row=struct('method','','check_interval',NaN,'runs',0, ...
    'counter_valid_runs',0,'counter_invalid_or_missing_runs',0, ...
    'checked_runs',0,'no_completed_check_runs',0, ...
    'zero_rejection_checked_runs',0,'zero_rejection_checked_fraction',NaN, ...
    'attempted_checks',0,'completed_checks',0,'rejected_checks',0, ...
    'pooled_rejection_fraction',NaN,'run_rejection_q25',NaN, ...
    'run_rejection_median',NaN,'run_rejection_q75',NaN, ...
    'run_rejection_p95',NaN,'run_rejection_max',NaN, ...
    'check_timing_available_runs',0,'safeguard_time_fraction_median',NaN, ...
    'safeguard_time_fraction_p95',NaN,'safeguard_time_fraction_max',NaN, ...
    'pooled_safeguard_time_fraction',NaN,'known_reference_failures',0, ...
    'reference_failure_unknown_runs',0,'known_coefficient_fallbacks',0, ...
    'coefficient_fallback_unknown_runs',0,'kkt_success_count',0,'kkt_success_fraction',NaN);
end

function draw_fractions(runs,methods,outdir)
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2,2,25,18]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); palette=lines(numel(methods));
for k=1:numel(methods)
    selected=runs(strcmp(runs.method,methods{k}),:);
    x=sort(selected.rejection_fraction(selected.has_completed_check));
    x=x(isfinite(x));
    if isempty(x), continue; end
    [locations,~,groups]=unique(x);
    count=accumarray(groups,1); cumulative=cumsum(count)/numel(x);
    % Include the left value at zero when there is no zero-rejection run.
    if locations(1)>0, locations=[0;locations]; cumulative=[0;cumulative]; end
    stairs(ax,[locations;1],[cumulative;1],'Color',palette(k,:), ...
        'LineWidth',1.4,'DisplayName',sprintf('%s (%d checked runs)',methods{k},numel(x)));
end
xlim(ax,[0,1]); ylim(ax,[0,1.02]); grid(ax,'on');
xlabel(ax,'Rejected / completed checks within a run');
ylabel(ax,'Fraction of runs that completed at least one check');
title(ax,{'Safeguard rejection-frequency distribution', ...
    'Runs without a completed check are counted separately in safeguard_summary.csv'}, ...
    'Interpreter','none','FontSize',9);
if any(runs.has_completed_check)
    legend(ax,'show','Location','southoutside','Interpreter','none','NumColumns',2);
end
exportgraphics(fig,fullfile(outdir,'safeguard_rejection_distribution.pdf'),'ContentType','vector');
end

function values=percentiles(x,probabilities)
x=sort(x(isfinite(x))); values=NaN(size(probabilities));
if isempty(x), return; end
for j=1:numel(probabilities)
    at=1+(numel(x)-1)*probabilities(j); lo=floor(at); hi=ceil(at);
    values(j)=x(lo)+(at-lo)*(x(hi)-x(lo));
end
end
