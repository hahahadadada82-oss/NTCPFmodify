function outputs = rr2_plot_accuracy(outdir,dataset_ids,selected_methods)
%RR2_PLOT_ACCURACY Plot saved absolute fitting trajectories and final quality.
%   rr2_plot_accuracy(outdir)
%   rr2_plot_accuracy(outdir,1)  % fixed first tensor, all saved starts
%   rr2_plot_accuracy(outdir,1,{'HFA-N-BF','HFB-N-AF','GN'}) % selected methods
% Optional dataset_ids is a vector of positive integer dataset IDs, selected
% from result.dataset, not file order. Omit it (or use []) for all datasets.
% Supports the actual run_reviewer4 / rr2_run_observed result schemas.
% No solver is run. No factor-error history is reconstructed or invented.
% trace.fit_direct, when present, is preferred to trace.fit; both are HALF
% the squared DATA residual. trace.F is never used for fitting curves.
% Explicit trace.is_accepted takes precedence. Older saved traces are used
% only with the verified producer metadata described in accepted_mask below.
% Curves end at the last recorded point; no value is extended after a stop.
% MATLAB R2021a; no Statistics and Machine Learning Toolbox is required.

if isstring(outdir), assert(isscalar(outdir)); outdir=char(outdir); end
assert(ischar(outdir) && isfolder(outdir),'Supply one existing result directory.');
explicit_selection=nargin>=3 && ~isempty(selected_methods);
if nargin<2, dataset_ids=[]; end
assert(isnumeric(dataset_ids) && isreal(dataset_ids) && ...
    (isempty(dataset_ids) || isvector(dataset_ids)) && all(isfinite(dataset_ids(:))) && ...
    all(dataset_ids(:)>=1 & dataset_ids(:)==fix(dataset_ids(:))), ...
    'dataset_ids must be a vector of positive integer IDs, or empty.');
dataset_ids=unique(reshape(dataset_ids,1,[]));
manifest=load(fullfile(outdir,'manifest.mat'));
assert(isfield(manifest,'cfg'),'manifest.mat must contain cfg.');
cfg=rr2_resolve_methods(manifest.cfg);
source_methods=cfg.methods;
if nargin<3 || isempty(selected_methods)
    chosen=1:numel(source_methods);
else
    selected_methods=reshape(cellstr(string(selected_methods)),1,[]);
    chosen=zeros(size(selected_methods));
    for k=1:numel(selected_methods)
        requested=r4_method_spec(selected_methods{k},cfg.history);
        found=find(strcmp({cfg.method_specs.canonical_id},requested.canonical_id));
        assert(isscalar(found),'Selected method %s is absent or ambiguous in the manifest.',selected_methods{k});
        chosen(k)=found;
    end
    assert(numel(unique(chosen))==numel(chosen),'Selected methods must be distinct.');
end
methods=source_methods(chosen);
method_specs=cfg.method_specs(chosen);
% Preserve actual source IDs for record lookup. Canonical IDs are internal
% compatibility keys, not display labels or new output-directory names.
selected_methods=methods;
selected_labels={method_specs.display_id};
[method_styles,~]=rr2_method_styles(methods,cfg.history);
assert(isscalar(cfg.max_time) && isfinite(cfg.max_time) && cfg.max_time>0, ...
    'A finite positive cfg.max_time is required for the common plotting horizon.');
assert(numel(unique(methods))==numel(methods),'Duplicate methods in manifest.');
files=dir(fullfile(outdir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
assert(~isempty(files),'No completed result MAT files found.');
plotdir=fullfile(outdir,'accuracy_plots');
if ~isempty(dataset_ids)
    tag=sprintf('%03d_',dataset_ids); tag=tag(1:end-1);
    if isscalar(dataset_ids), tag=['dataset_',tag]; else, tag=['datasets_',tag]; end
    plotdir=fullfile(plotdir,tag);
end
if explicit_selection
    tags=cellfun(@(x)regexprep(x,'[^a-zA-Z0-9]','_'),selected_labels,'UniformOutput',false);
    plotdir=fullfile(plotdir,['methods_',strjoin(tags,'__')]);
end
if ~isfolder(plotdir), mkdir(plotdir); end
nrun=numel(files);
rows=struct([]); norm_cache=containers.Map('KeyType','char','ValueType','any');
histories=cell(1,nrun);
selected_count=0; available_dataset_ids=zeros(1,nrun);

for k=1:nrun
    saved=load(fullfile(files(k).folder,files(k).name),'result');
    assert(isfield(saved,'result'),'Missing result in %s.',files(k).name);
    r=saved.result;
    assert(all(isfield(r,{'problem_id','method','class_id','dataset','start', ...
        'runtime','metrics','trace'})),'Unsupported result schema: %s.',files(k).name);
    assert(isnumeric(r.dataset) && isreal(r.dataset) && isscalar(r.dataset) && ...
        isfinite(r.dataset) && r.dataset>=1 && r.dataset==fix(r.dataset), ...
        'Invalid result.dataset in %s.',files(k).name);
    available_dataset_ids(k)=r.dataset;
    if ~isempty(dataset_ids) && ~ismember(r.dataset,dataset_ids), continue; end
    if ~any(strcmp(methods,r.method)), continue; end
    selected_count=selected_count+1;
    [resolved_method,method_source,acceptance]=rr2_result_method(r,cfg);
    key=sprintf('c%d_d%d',r.class_id,r.dataset);
    if isKey(norm_cache,key)
        norm_info=norm_cache(key);
    else
        norm_info=instance_norm(outdir,r,manifest);
        norm_cache(key)=norm_info;
    end
    row.problem=char(r.problem_id); row.method=char(r.method);
    row.method_family=resolved_method.family; row.method_history=resolved_method.history;
    row.method_canonical_id=resolved_method.canonical_id; row.method_metadata_source=method_source;
    row.halpern_safeguard=acceptance.halpern_safeguard;
    row.acceptance_mode=acceptance.acceptance_mode;
    row.class_id=r.class_id; row.dataset=r.dataset; row.start=r.start;
    row.xi=scalar_field(r,'xi',NaN);
    row.runtime=r.runtime;
    row.budget_overrun=max(0,r.runtime-cfg.max_time);
    row.final_return_within_budget=r.runtime<=cfg.max_time;
    row.f_data=scalar_field(r.metrics,'fit',NaN);
    row.F_xi=scalar_field(r.metrics,'objective',NaN); % separate solver-objective audit
    row.absolute_residual=scalar_field(r.metrics,'residual_norm',NaN);
    row.relative_residual=scalar_field(r.metrics,'relerr',NaN);
    row.kkt_absolute=scalar_field(r.metrics,'kkt_abs',NaN);
    row.kkt_relative=scalar_field(r.metrics,'kkt_rel',NaN);
    row.final_feasible=scalar_field(r.metrics,'nonnegative',false)==1;
    row.final_finite=scalar_field(r.metrics,'finite',false)==1;
    row.kkt_target=scalar_field(cfg,'kkt_target',NaN);
    row.final_kkt_target_satisfied=row.final_finite && row.final_feasible && ...
        isfinite(row.kkt_target) && row.kkt_target>0 && ...
        isfinite(row.kkt_relative) && row.kkt_relative<=row.kkt_target;
    row.validation_time=scalar_field(r,'validation_time',NaN);
    row.observation_norm=norm_info.value;
    row.observation_norm_source=norm_info.source;
    row.has_true_factors=norm_info.has_truth;
    row.noiseless_with_truth=false;
    if norm_info.has_truth && isfield(r,'spec') && isfield(r.spec,'noise_levels')
        noise=r.spec.noise_levels;
        row.noiseless_with_truth=isnumeric(noise) && isreal(noise) && ~isempty(noise) && ...
            all(isfinite(noise(:))) && all(noise(:)==0);
    end
    row.factor_direction_error=NaN; row.factor_weight_error=NaN;
    row.factor_directions_defined=false;
    if norm_info.has_truth && isfield(r,'factor_recovery')
        rec=r.factor_recovery;
        row.factor_directions_defined=logical(scalar_field(rec,'no_zero_columns',false));
        if row.factor_directions_defined
            row.factor_direction_error=scalar_field(rec,'direction_error',NaN);
        end
        row.factor_weight_error=scalar_field(rec,'weight_error',NaN);
    end
    row.status='unknown';
    if isfield(r,'status'), row.status=char(string(r.status)); end
    row.accepted_policy_source='unverified'; row.trace_issue='';
    row.fit_trace_source='trace.fit'; row.has_relative_direct_trace=false;
    row.accepted_points=0; row.within_budget_points=0; row.invalid_fit_points=0;
    row.first_observed_time=NaN; row.last_observed_time=NaN;
    row.invalid_snapshot_points=0;
    row.source_file=files(k).name;
    try
        tr=r.trace;
        assert(all(isfield(tr,{'t','fit'})),'Missing trace.t or trace.fit.');
        fit_field='fit';
        if isfield(tr,'fit_direct'), fit_field='fit_direct'; row.fit_trace_source='trace.fit_direct (offline direct validation)'; end
        assert(isnumeric(tr.t) && isnumeric(tr.(fit_field)) && isreal(tr.t) && isreal(tr.(fit_field)), ...
            'Trace time and fit must be real numeric arrays.');
        t=tr.t(:); f=tr.(fit_field)(:);
        assert(numel(t)==numel(f),'Trace lengths disagree.');
        [accepted,policy]=accepted_mask(r,numel(t),resolved_method,acceptance);
        row.accepted_policy_source=policy;
        row.accepted_points=sum(accepted);
        row.invalid_fit_points=sum(accepted & (~isfinite(f) | f<0));
        snapshot_ok=true(size(t));
        if isfield(tr,'snapshot_feasible')
            assert(numel(tr.snapshot_feasible)==numel(t),'Snapshot feasibility length disagrees.');
            snapshot_ok=tr.snapshot_feasible(:)==1;
        end
        row.invalid_snapshot_points=sum(accepted & ~snapshot_ok);
        eligible=accepted & snapshot_ok & isfinite(t) & t>=0 & t<=cfg.max_time & isfinite(f) & f>=0;
        t=t(eligible); f=f(eligible);
        row.within_budget_points=numel(t);
        assert(all(diff(t)>=0),'Accepted timestamps are not monotone.');
        h=struct('t',t,'fit',f);
        h.recorded_fields={};
        history_fields={'iter','kkt_rel','kkt_rel_direct','factor_direction_error','factor_weight_error', ...
            'factor_error_legacy','relative_residual_direct'};
        for hf=1:numel(history_fields)
            name=history_fields{hf}; h.(name)=NaN(size(t));
            if isfield(tr,name)
                h.recorded_fields{end+1}=name;
                v=tr.(name);
                assert(isnumeric(v) && isreal(v) && numel(v)==numel(accepted), ...
                    'History field %s must align with trace.t.',name);
                v=v(:); h.(name)=v(eligible);
            end
        end
        row.has_relative_direct_trace=isfield(tr,'relative_residual_direct');
        histories{selected_count}=h;
        if isempty(t)
            row.trace_issue='No finite nonnegative accepted data fit within budget.';
        else
            row.first_observed_time=t(1); row.last_observed_time=t(end);
        end
    catch exception
        row.trace_issue=exception.message;
    end
    rows(selected_count)=row; %#ok<AGROW>
    clear saved r;
end
assert(isempty(dataset_ids) || all(ismember(dataset_ids,available_dataset_ids)), ...
    'At least one requested dataset ID has no saved result.');
assert(selected_count>0,'No runs match dataset_ids.');
histories=histories(1:selected_count);
gridt=rr2_time_grid(histories,1:selected_count,cfg.max_time);
fit_curves=NaN(selected_count,numel(gridt));
relative_direct_curves=NaN(selected_count,numel(gridt));
for k=1:selected_count
    h=histories{k}; if isempty(h) || isempty(h.t), continue; end
    [t,ix]=unique(h.t,'last'); f=h.fit(ix);
    relative=h.relative_residual_direct(ix);
    relative(~isfinite(relative) | relative<0)=NaN;
    if numel(t)==1
        fit_curves(k,gridt==t(1))=f(1);
        relative_direct_curves(k,gridt==t(1))=relative(1);
    else
        fit_curves(k,:)=interp1(t,f,gridt,'previous',NaN);
        relative_direct_curves(k,:)=interp1(t,relative,gridt,'previous',NaN);
    end
end

quality=struct2table(rows);
quality.complete_pair=false(height(quality),1);
ids=unique(quality.problem); coverage_rows=struct([]);
for p=1:numel(ids)
    ix=find(strcmp(quality.problem,ids{p})); found=quality.method(ix);
    assert(numel(unique(found))==numel(found),'Duplicate method for problem %s.',ids{p});
    complete=numel(found)==numel(methods) && all(ismember(methods,found));
    quality.complete_pair(ix)=complete;
    coverage_rows(p).problem=ids{p}; %#ok<AGROW>
    coverage_rows(p).class_id=quality.class_id(ix(1));
    coverage_rows(p).complete_pair=complete;
    coverage_rows(p).n_saved_jobs=numel(found);
    coverage_rows(p).n_missing_jobs=numel(methods)-numel(found);
    coverage_rows(p).missing_methods=strjoin(setdiff(methods,found),',');
end
writetable(quality,fullfile(plotdir,'final_direct_quality_by_run.csv'));
writetable(struct2table(coverage_rows),fullfile(plotdir,'paired_coverage.csv'));
if any(~cellfun(@isempty,quality.trace_issue))
    warning('RR2:TraceCoverage', ...
        '%d runs have a trace issue; see final_direct_quality_by_run.csv.', ...
        sum(~cellfun(@isempty,quality.trace_issue)));
end
if any(~isfinite(quality.observation_norm) & ~quality.has_relative_direct_trace)
    warning('RR2:ObservationNorm', ...
        'Some observation norms are unavailable; those relative trajectories are not plotted.');
end

curve_rows=struct([]); final_rows=struct([]); ic=0; jf=0; figures={};
classes=unique(quality.class_id(quality.complete_pair));
for c=reshape(classes,1,[])
    class_ix=find(quality.class_id==c & quality.complete_pair);
    relative_curves=NaN(numel(class_ix),numel(gridt));
    for k=1:numel(class_ix)
        ii=class_ix(k); yn=quality.observation_norm(ii);
        if quality.has_relative_direct_trace(ii)
            relative_curves(k,:)=relative_direct_curves(ii,:);
        elseif isfinite(yn) && yn>0
            relative_curves(k,:)=sqrt(2)*sqrt(fit_curves(ii,:))/yn;
        elseif yn==0
            relative_curves(k,fit_curves(ii,:)==0)=0;
            relative_curves(k,fit_curves(ii,:)>0)=Inf;
        end
    end
    fig=new_figure(17.8,18); layout=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    fit_floor=display_floor(fit_curves(class_ix,:));
    rel_floor=display_floor(relative_curves);
    axes_list=[nexttile(layout),nexttile(layout)];
    for a=1:2, hold(axes_list(a),'on'); end
    for s=1:numel(methods)
        local=find(strcmp(quality.method(class_ix),methods{s}));
        ix=class_ix(local);
        [fq,fn]=column_quantiles(fit_curves(ix,:));
        [rq,rn]=column_quantiles(relative_curves(local,:));
        line_name=sprintf('%s (paired n=%d)',method_styles(s).label,numel(ix));
        draw_band(axes_list(1),gridt,fq,method_styles(s),line_name,fit_floor);
        draw_band(axes_list(2),gridt,rq,method_styles(s),line_name,rel_floor);
        for it=1:numel(gridt)
            ic=ic+1;
            curve_rows(ic).class_id=c; %#ok<AGROW>
            curve_rows(ic).method=methods{s};
            curve_rows(ic).time=gridt(it); curve_rows(ic).n_paired=numel(ix);
            curve_rows(ic).n_fit=fn(it); curve_rows(ic).n_relative=rn(it);
            curve_rows(ic).fit_q25=fq(1,it); curve_rows(ic).fit_median=fq(2,it);
            curve_rows(ic).fit_q75=fq(3,it);
            curve_rows(ic).relative_q25=rq(1,it); curve_rows(ic).relative_median=rq(2,it);
            curve_rows(ic).relative_q75=rq(3,it);
            curve_rows(ic).fit_plot_floor=fit_floor;
            curve_rows(ic).relative_plot_floor=rel_floor;
        end
    end
    finish_time_axis(axes_list(1),'Data fit (half squared residual)',cfg.max_time);
    finish_time_axis(axes_list(2),'Relative reconstruction residual',cfg.max_time);
    title(axes_list(1),sprintf('Class %d: accepted data fit, median and IQR',c));
    title(axes_list(2),'Accepted relative residual, median and IQR');
    legend(axes_list(1),'show','Location','southoutside','NumColumns',min(4,numel(methods)), ...
        'Interpreter','none','FontSize',9.5);
    filename=fullfile(plotdir,sprintf('class_%02d_absolute_trajectories.pdf',c));
    exportgraphics(fig,filename,'ContentType','vector'); close(fig);
    figures{end+1}=filename; %#ok<AGROW>

    % Keep the overall success denominator visible, and separately show the
    % conditional quality of returns that pass the regularized KKT target.
    fig=distribution_figure(quality,class_ix,methods,method_styles, ...
        {'f_data','f_data_kkt'}, ...
        {'Final unregularized data fit f (half squared residual)', ...
        'Final f among returns satisfying the regularized KKT target'},c);
    filename=fullfile(plotdir,sprintf('class_%02d_final_data_fit.pdf',c));
    exportgraphics(fig,filename,'ContentType','vector'); close(fig);
    figures{end+1}=filename; %#ok<AGROW>

    final_metrics={'relative_residual','kkt_relative'};
    final_labels={'Final direct relative residual','Final relative KKT residual (regularized objective)'};
    fig=distribution_figure(quality,class_ix,methods,method_styles,final_metrics,final_labels,c);
    filename=fullfile(plotdir,sprintf('class_%02d_final_direct_kkt.pdf',c));
    exportgraphics(fig,filename,'ContentType','vector'); close(fig);
    figures{end+1}=filename; %#ok<AGROW>
    if any(quality.has_true_factors(class_ix))
        metrics={'factor_direction_error','factor_weight_error'};
        labels={'Final factor direction error','Final component weight error'};
        fig=distribution_figure(quality,class_ix,methods,method_styles,metrics,labels,c);
        filename=fullfile(plotdir,sprintf('class_%02d_final_factor_errors.pdf',c));
        exportgraphics(fig,filename,'ContentType','vector'); close(fig);
        figures{end+1}=filename; %#ok<AGROW>
    end
    metrics={'f_data','f_data_kkt','relative_residual','kkt_absolute','kkt_relative', ...
        'factor_direction_error','factor_weight_error'};
    for s=1:numel(methods)
        ix=class_ix(strcmp(quality.method(class_ix),methods{s}));
        for j=1:numel(metrics)
            metric_ix=ix; scope='all_paired_returns';
            if strcmp(metrics{j},'f_data_kkt')
                metric_ix=ix(quality.final_kkt_target_satisfied(ix));
                v=quality.f_data(metric_ix); scope='regularized_KKT_qualified_subset';
            else
                v=quality.(metrics{j})(metric_ix);
            end
            q=sample_quantiles(v,[0,0.25,0.5,0.75,1]);
            jf=jf+1;
            final_rows(jf).class_id=c; final_rows(jf).method=methods{s}; %#ok<AGROW>
            final_rows(jf).metric=metrics{j}; final_rows(jf).n_paired=numel(ix);
            final_rows(jf).distribution_scope=scope;
            final_rows(jf).distribution_denominator=numel(metric_ix);
            final_rows(jf).n_finite=sum(isfinite(v)); final_rows(jf).n_nan=sum(isnan(v));
            final_rows(jf).n_inf=sum(isinf(v)); final_rows(jf).n_zero=sum(v==0);
            final_rows(jf).n_finite_feasible=sum(quality.final_finite(ix) & quality.final_feasible(ix));
            final_rows(jf).n_kkt_target_satisfied=sum(quality.final_kkt_target_satisfied(ix));
            final_rows(jf).kkt_target=quality.kkt_target(ix(1));
            final_rows(jf).minimum=q(1); final_rows(jf).q25=q(2);
            final_rows(jf).median=q(3); final_rows(jf).q75=q(4); final_rows(jf).maximum=q(5);
            final_rows(jf).n_budget_overruns=sum(quality.budget_overrun(ix)>0);
        end
    end
end
if ~isempty(curve_rows)
    writetable(struct2table(curve_rows),fullfile(plotdir,'absolute_trajectory_summary.csv'));
    writetable(struct2table(final_rows),fullfile(plotdir,'final_direct_quality_summary.csv'));
else
    warning('RR2:NoCompletePairs','No complete paired group: raw quality and coverage CSVs were saved.');
end
success_rows=struct([]);
for c=reshape(unique(quality.class_id),1,[])
    [fig,class_success]=success_figure(quality,methods,method_styles,c);
    filename=fullfile(plotdir,sprintf('class_%02d_accuracy_success.pdf',c));
    exportgraphics(fig,filename,'ContentType','vector'); close(fig);
    figures{end+1}=filename; %#ok<AGROW>
    success_rows=[success_rows,class_success]; %#ok<AGROW>
end
writetable(struct2table(success_rows),fullfile(plotdir,'accuracy_success_summary.csv'));
history_output=rr2_plot_history(quality,histories,methods,method_styles,cfg,plotdir);
figures=[figures,history_output.figures];
policy={ ...
    'Fitting trajectories prefer trace.fit_direct when present, otherwise trace.fit; both mean HALF the squared DATA residual, never trace.F.', ...
    'Final f_data=metrics.fit is the unregularized data fit; F_xi=metrics.objective is retained as a separate audit column and is never substituted for f.', ...
    'The first final_data_fit ECDF includes all complete paired returns, including time/iteration limits and runs that did not reach the KKT target; its denominator is every paired return for that method.', ...
    'The second final_data_fit panel is explicitly conditional on finite feasible returns passing the common regularized KKT target; its denominator is that method''s number of target hits. A zero-hit method has no conditional curve.', ...
    'Final-data-fit legend counts finite metric values, finite feasible returns (feas), and independently validated regularized KKT target hits as KKT M/N; all per-run flags and solver status remain in the CSV.', ...
    'The f_data_kkt summary states its conditional distribution denominator separately from n_paired, so a good conditional fit cannot hide the overall failure fraction.', ...
    'Direct fields are offline validation at genuinely recorded accepted points; original solver timestamps remain unchanged.', ...
    'KKT trajectory trace.kkt_rel is the timed online stopping quantity; trace.kkt_rel_direct is separately labelled offline validation.', ...
    'Relative curves prefer saved relative_residual_direct; otherwise they use sqrt(2*selected fit)/norm(Y) for the actual observation scale.', ...
    'Explicit trace.is_accepted is authoritative; verified older producer schemas are documented per run.', ...
    'diagnostic_trace and candidate/trial objectives are never read.', ...
    'Optional dataset_ids filters actual result.dataset IDs; all saved starts are retained, not selected by achieved quality.', ...
    'Optional selected_methods filters resolved canonical IDs; all plots and pairing denominators use exactly that selected set.', ...
    'Family colors and BF/AF line/marker styles identify actual method metadata; legacy aliases retain their saved history.', ...
    'The manifest and saved acceptance metadata are checked separately from family/history; unchecked Halpern steps are not filtered as safeguard checkpoints.', ...
    'Only complete method/problem pairs enter trajectory/distribution plots; every selected saved run remains in the raw CSV.', ...
    'Success fractions, like final ECDFs, use only complete method-paired problem groups as their denominator.', ...
    'A missing result is unfinished work, not numerical failure; incomplete groups and missing jobs are reported separately.', ...
    'Saved nonfinite/infeasible numerical returns remain in complete-pair denominators and are unsuccessful.', ...
    'Plots with incomplete groups are preliminary; a formal batch requires all planned jobs to complete.', ...
    'Entirely absent problems cannot be inferred from saved runs; pair coverage and success denominators are reported.', ...
    'Fit success uses relative residual thresholds 1e-6, 1e-8, 1e-10 only for truth-backed instances with explicitly zero noise_levels.', ...
    'KKT success uses normalized residual thresholds 1e-6 and 1e-8; nonfinite/infeasible returns count as unsuccessful.', ...
    'Success uses final returned points, not strictly budget-limited points; budget overruns and successful overruns are reported separately.', ...
    'Accuracy success is a numerical threshold outcome, not a certificate of local or global optimality.', ...
    'Only finite nonnegative accepted fits with timestamps <= cfg.max_time enter trajectories.', ...
    'Previous-value interpolation is restricted to each run''s first-to-last recorded timestamps; points outside that observed support remain NaN.', ...
    'A stopped or failed run is never extended by repeating its final value. A single recorded point contributes only at its own coordinate.', ...
    'No cumulative minimum, optimum subtraction, smoothing, or invented e(k) history is used.', ...
    'Separate recorded-history comparison figures subtract fixed best-observed references, with scope and conventions documented in recorded_history_policy.txt.', ...
    'Trajectory quantiles use finite available observations; n_fit and n_relative give each time-specific denominator, which can decrease when runs end.', ...
    'Legend paired n is the total paired-run count, not a claim that all runs contribute at every time; first_observed_time and last_observed_time are saved per run.', ...
    'Final distributions use saved independent direct validation at the returned point, which may follow budget overrun.', ...
    'The saved KKT residual uses the gradient of the regularized objective; data-fitting metrics exclude the ridge term.', ...
    'Except for the explicitly conditional f_data_kkt panel, final metric ECDF denominators include all complete paired runs, including undefined/nonfinite metrics.', ...
    'Final factor-error distributions use saved shared-permutation validation; separate history figures require genuinely recorded trace fields.', ...
    'Zero-column directions are NaN. Negative/nonfinite trace fits are excluded and counted, never clamped to zero.', ...
    'Log figures display exact zeros at an explicitly recorded plotting floor; CSV values remain unchanged.', ...
    'Quantiles interpolate sorted finite observations at index 1+(n-1)*p; no Statistics toolbox is used.'};
fid=fopen(fullfile(plotdir,'accuracy_plot_policy.txt'),'w');
assert(fid>=0,'Could not open plot policy file.');
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
for k=1:numel(policy), fprintf(fid,'%s\n',policy{k}); end
save(fullfile(plotdir,'accuracy_plot_manifest.mat'),'cfg','gridt','policy','figures','dataset_ids', ...
    'source_methods','selected_methods','selected_labels','method_specs','history_output');
outputs=struct('directory',plotdir,'figures',{figures}, ...
    'n_saved_runs',height(quality),'n_complete_pairs',sum([coverage_rows.complete_pair]));
fprintf('Saved absolute accuracy plots and tables to %s\n',plotdir);
end

function [mask,source]=accepted_mask(r,n,spec,acceptance)
tr=r.trace;
if isfield(tr,'is_accepted')
    v=tr.is_accepted(:);
    assert((isnumeric(v) || islogical(v)) && isreal(v) && numel(v)==n && ...
        all(isfinite(v)) && all(v==0 | v==1),'Invalid trace.is_accepted flags.');
    mask=logical(v); source='explicit trace.is_accepted'; return;
end
assert(isfield(r,'details'),'Missing acceptance flags and verified producer metadata.');
d=r.details; method=spec.family;
if spec.is_halpern
    if acceptance.halpern_safeguard
        assert(isfield(tr,'iter') && isfield(d,'checkpoint_iters') && numel(tr.iter)==n, ...
            'Cannot identify safeguarded checkpoints from saved metadata.');
        mask=tr.iter(:)==0 | ismember(tr.iter(:),d.checkpoint_iters(:));
        source='verified safeguarded r4_run_block: initial/returned point and checkpoint_iters';
    else
        assert(acceptance.verified_from_saved_metadata && isfield(tr,'iter') && ...
            numel(tr.iter)==n && isfield(d,'objective_iters') && isfield(d,'returned_iteration'), ...
            'Cannot verify the producer of the unchecked accepted trace.');
        mask=true(n,1);
        source='verified unchecked r4_run_block: every recorded iterate is accepted';
    end
elseif any(strcmp(method,{'AHALS','HER'}))
    assert(isfield(tr,'iter') && numel(tr.iter)==n && isfield(d,'objective_iters') ...
        && isfield(d,'returned_iteration'),'Unrecognized block trace producer.');
    mask=true(n,1);
    source='verified r4_run_block schema: actual AHALS/HER iterates, not diagnostic_trace';
elseif strcmp(method,'L-BFGS-B') && isfield(d,'trace_policy') && ...
        startsWith(char(d.trace_policy),'Accepted points detected from MEX completed-iteration counter')
    mask=true(n,1); source='verified L-BFGS-B producer: completed-iteration acceptance counter';
elseif strcmp(method,'GN') && isfield(d,'trace_policy') && ...
        startsWith(char(d.trace_policy),'JHF is evaluated at the current accepted point')
    mask=true(n,1); source='verified Tensorlab producer: accepted-point JHF callbacks';
else
    error('RR2:AcceptanceUnknown','No explicit flags or verified accepted-trace schema for %s.',method);
end
end

function info=instance_norm(outdir,r,manifest)
info=struct('value',NaN,'source','unavailable','has_truth',false);
file=fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',r.class_id,r.dataset));
if isfile(file)
    variables=whos('-file',file); names={variables.name};
    if any(strcmp(names,'Y'))
        d=load(file,'Y'); assert(isnumeric(d.Y) && isreal(d.Y),'Saved Y must be real numeric.');
        info.value=norm(d.Y(:)); info.source='norm of saved instance Y';
        info.has_truth=any(strcmp(names,'Utrue')); return;
    end
end
if isfield(manifest,'raw_norm') && isfield(manifest,'data_scale')
    assert(isscalar(manifest.raw_norm) && isfinite(manifest.raw_norm) && manifest.raw_norm>=0 ...
        && isscalar(manifest.data_scale) && isfinite(manifest.data_scale) && manifest.data_scale>0, ...
        'Invalid observed-data norm metadata.');
    info.value=manifest.raw_norm/manifest.data_scale;
    info.source='rr2_run_observed manifest raw_norm/data_scale';
end
end

function value=scalar_field(s,name,default)
value=default;
if isfield(s,name)
    v=s.(name);
    assert((isnumeric(v) || islogical(v)) && isreal(v) && isscalar(v), ...
        'Expected a real scalar field: %s.',name);
    value=v;
end
end

function [q,n]=column_quantiles(values)
q=NaN(3,size(values,2)); n=sum(isfinite(values),1);
for j=1:size(values,2), q(:,j)=sample_quantiles(values(:,j),[0.25,0.5,0.75]).'; end
end

function q=sample_quantiles(values,probabilities)
v=sort(values(isfinite(values))); q=NaN(size(probabilities));
if isempty(v), return; end
for j=1:numel(probabilities)
    x=1+(numel(v)-1)*probabilities(j); lo=floor(x); hi=ceil(x);
    q(j)=v(lo)+(x-lo)*(v(hi)-v(lo));
end
end

function fig=new_figure(width,height)
fig=figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2,2,width,height]);
end

function draw_band(ax,t,q,style,name,floor_value)
valid=all(isfinite(q),1);
changes=diff([false,valid,false]); first=find(changes==1); last=find(changes==-1)-1;
for k=1:numel(first)
    ix=first(k):last(k);
    x=t(ix); lo=max(q(1,ix),floor_value); hi=max(q(3,ix),floor_value);
    fill(ax,[x,fliplr(x)],[lo,fliplr(hi)],style.color,'FaceAlpha',0.12, ...
        'EdgeColor','none','HandleVisibility','off');
end
y=q(2,:); below=isfinite(y) & y<floor_value; y(below)=floor_value;
markers=unique(round(linspace(1,numel(t),min(10,numel(t)))));
plot(ax,t,y,'Color',style.color,'LineStyle',style.line_style, ...
    'Marker',style.marker,'MarkerIndices',markers,'MarkerSize',4, ...
    'LineWidth',1.6,'DisplayName',name);
end

function finish_time_axis(ax,label,horizon)
set(ax,'YScale','log','FontSize',10.5,'LineWidth',0.8); grid(ax,'on');
xlim(ax,[0,horizon]); xlabel(ax,'Elapsed time (s)'); ylabel(ax,label);
end

function value=display_floor(values)
positive=values(isfinite(values) & values>0);
if isempty(positive), value=1e-16;
else
    value=min(positive)/10;
    if value<=0, value=min(positive); end
end
end

function fig=distribution_figure(quality,class_ix,methods,styles,metrics,labels,class_id)
data_fit_panel=any(strcmp(metrics,'f_data'));
if data_fit_panel, fig=new_figure(22,26); else, fig=new_figure(17.8,18); end
layout=tiledlayout(fig,numel(metrics),1,'TileSpacing','compact','Padding','compact');
for j=1:numel(metrics)
    ax=nexttile(layout); hold(ax,'on');
    conditional=strcmp(metrics{j},'f_data_kkt');
    field=metrics{j}; population=class_ix;
    if conditional
        field='f_data'; population=class_ix(quality.final_kkt_target_satisfied(class_ix));
    end
    all_values=quality.(field)(population); floor_value=display_floor(all_values);
    for s=1:numel(methods)
        paired_ix=class_ix(strcmp(quality.method(class_ix),methods{s}));
        ix=paired_ix;
        if conditional, ix=paired_ix(quality.final_kkt_target_satisfied(paired_ix)); end
        v=quality.(field)(ix); v=sort(v(isfinite(v) & v>=0));
        label=sprintf('%s (%d/%d finite)',styles(s).label,numel(v),numel(ix));
        if data_fit_panel
            nfeasible=sum(quality.final_finite(paired_ix) & quality.final_feasible(paired_ix));
            nkkt=sum(quality.final_kkt_target_satisfied(paired_ix));
            label=sprintf('%s (finite %d/%d; feas %d; KKT %d/%d)', ...
                styles(s).label,numel(v),numel(ix),nfeasible,nkkt,numel(paired_ix));
        end
        if isempty(v)
            plot(ax,NaN,NaN,'Color',styles(s).color,'LineStyle',styles(s).line_style, ...
                'Marker',styles(s).marker,'LineWidth',1.6,'DisplayName',label);
        else
            [x,last]=unique(v,'last'); x=max(x,floor_value);
            left=floor_value/2; if left<=0, left=floor_value; end
            xx=[left;x]; yy=[0;last/numel(ix)];
            stairs(ax,xx,yy,'Color',styles(s).color, ...
                'LineStyle',styles(s).line_style,'LineWidth',1.6,'DisplayName',label);
            markers=unique(round(linspace(1,numel(xx),min(10,numel(xx)))));
            plot(ax,xx(markers),yy(markers),'LineStyle','none','Marker',styles(s).marker, ...
                'MarkerSize',4,'Color',styles(s).color,'HandleVisibility','off');
        end
    end
    set(ax,'XScale','log','FontSize',10.5,'LineWidth',0.8); grid(ax,'on'); ylim(ax,[0,1.02]);
    xlabel(ax,labels{j}); ylabel(ax,'Fraction of paired runs');
    title(ax,sprintf('Class %d: final returned points; log display floor %.3g',class_id,floor_value));
    if conditional
        ylabel(ax,'Fraction of KKT-qualified returns (conditional)');
        title(ax,{sprintf('Class %d: regularized KKT <= %.0e', ...
            class_id,quality.kkt_target(class_ix(1))), ...
            sprintf('Conditional on target hit; log display floor %.3g',floor_value)});
        if isempty(population)
            text(ax,0.5,0.5,'No returned point reached the common KKT target', ...
                'Units','normalized','HorizontalAlignment','center','FontSize',10);
        end
    end
    if j==1
        columns=min(4,numel(methods));
        if data_fit_panel, columns=min(2,numel(methods)); end
        legend(ax,'show','Location','southoutside','NumColumns',columns, ...
            'Interpreter','none','FontSize',9.5);
    end
end
end

function [fig,rows]=success_figure(quality,methods,styles,class_id)
% Complete-pair denominator; missing jobs are unfinished, not failed results.
class_ix=find(quality.class_id==class_id);
ids=unique(quality.problem(class_ix)); noiseless=false(size(ids));
complete=false(size(ids));
for p=1:numel(ids)
    ix=class_ix(strcmp(quality.problem(class_ix),ids{p}));
    flags=quality.noiseless_with_truth(ix);
    assert(all(flags==flags(1)),'Inconsistent noise/truth metadata for problem %s.',ids{p});
    noiseless(p)=flags(1);
    complete(p)=all(quality.complete_pair(ix));
end
if any(noiseless)
    metric_names={'relative_residual','kkt_relative'};
    thresholds={[1e-6,1e-8,1e-10],[1e-6,1e-8]};
    panel_ids={ids(noiseless),ids};
    panel_labels={'Noise-free relative reconstruction residual','Normalized KKT residual (regularized objective)'};
    scopes={'noise_free_with_truth','all_selected_instances'};
else
    metric_names={'kkt_relative'}; thresholds={[1e-6,1e-8]}; panel_ids={ids};
    panel_labels={'Normalized KKT residual (regularized objective)'};
    scopes={'all_selected_instances'};
end
fig=new_figure(17.8,8*numel(metric_names));
layout=tiledlayout(fig,numel(metric_names),1,'TileSpacing','compact','Padding','compact');
rows=struct([]); counter=0;
for j=1:numel(metric_names)
    scope_ids=panel_ids{j}; scope_mask=ismember(ids,scope_ids);
    eligible_ids=ids(scope_mask & complete); denominator=numel(eligible_ids);
    scope_ix=class_ix(ismember(quality.problem(class_ix),scope_ids));
    n_incomplete=numel(scope_ids)-denominator;
    n_missing_jobs=numel(scope_ids)*numel(methods)-numel(scope_ix);
    limits=thresholds{j}; fractions=NaN(numel(limits),numel(methods));
    for s=1:numel(methods)
        ix=class_ix(strcmp(quality.method(class_ix),methods{s}) & ...
            ismember(quality.problem(class_ix),eligible_ids));
        values=quality.(metric_names{j})(ix);
        valid=quality.final_feasible(ix) & quality.final_finite(ix) & ...
            isfinite(values) & values>=0;
        overrun=quality.budget_overrun(ix)>0;
        for h=1:numel(limits)
            success=valid & values<=limits(h);
            numerator=sum(success);
            if denominator>0, fractions(h,s)=numerator/denominator; end
            counter=counter+1;
            rows(counter).class_id=class_id; %#ok<AGROW>
            rows(counter).method=methods{s}; rows(counter).metric=metric_names{j};
            rows(counter).scope=scopes{j}; rows(counter).threshold=limits(h);
            rows(counter).numerator=numerator; rows(counter).denominator=denominator;
            rows(counter).success_fraction=fractions(h,s);
            rows(counter).n_saved_results=numel(ix);
            rows(counter).n_complete_pairs=denominator;
            rows(counter).n_groups_with_saved_results=numel(scope_ids);
            rows(counter).n_incomplete_groups=n_incomplete;
            rows(counter).n_missing_jobs_all_methods=n_missing_jobs;
            rows(counter).n_missing_jobs_for_method=numel(scope_ids)- ...
                sum(strcmp(quality.method(scope_ix),methods{s}));
            rows(counter).preliminary=n_incomplete>0;
            rows(counter).n_nonfinite_or_infeasible=sum(~valid);
            rows(counter).n_budget_overruns=sum(overrun);
            rows(counter).n_successful_overruns=sum(success & overrun);
            rows(counter).n_unknown_runtime=sum(~isfinite(quality.runtime(ix)));
            rows(counter).evaluation_point='final_returned';
        end
    end
    ax=nexttile(layout); bars=bar(ax,fractions,'grouped');
    for s=1:numel(methods)
        bars(s).FaceColor=styles(s).fill_color; bars(s).DisplayName=styles(s).label;
        bars(s).EdgeColor=styles(s).color; bars(s).LineStyle=styles(s).line_style;
    end
    set(ax,'XTick',1:numel(limits),'XTickLabel', ...
        arrayfun(@(x)sprintf('%.0e',x),limits,'UniformOutput',false), ...
        'FontSize',10.5,'LineWidth',0.8);
    ylim(ax,[0,1.05]); grid(ax,'on');
    xlabel(ax,[panel_labels{j},' threshold']); ylabel(ax,'Fraction meeting threshold');
    if n_incomplete>0
        title(ax,sprintf('Class %d: preliminary, %d/%d saved groups complete', ...
            class_id,denominator,numel(scope_ids)));
    else
        title(ax,sprintf('Class %d: final returned points, %d complete pairs',class_id,denominator));
    end
    if denominator==0
        text(ax,0.5,0.5,'No complete pairs: success fraction is undefined', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',10);
    end
    if j==1
        legend(ax,'show','Location','southoutside','NumColumns',min(4,numel(methods)), ...
            'Interpreter','none','FontSize',9.5);
    end
end
title(layout,'Accuracy thresholds; budget overruns reported separately','FontSize',11);
end
