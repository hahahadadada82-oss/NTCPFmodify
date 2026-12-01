function pooled = rr2_pool_profiles(outdirs,output_dir,profile_kind)
%RR2_POOL_PROFILES Pool classwise profiles without copying or changing runs.
% Requires r4_analyze to have completed for every supplied directory.
% Only homogeneous KKT/objective/gamma protocols may be pooled. The
% historical per-class iteration ceilings may differ; KKT tolerance may not.
% profile_kind is primary (default), kkt, or objective_gap. The latter writes
% a separately labelled unregularized-data-fit progress profile from the
% SAME online main trajectories. Old F_xi gap profiles must be reanalyzed.
if nargin<3, profile_kind='primary'; end
assert(any(strcmp(profile_kind,{'primary','kkt','objective_gap'})), ...
    'Choose primary, kkt, or objective_gap.');
if ischar(outdirs) || isstring(outdirs), outdirs=cellstr(outdirs); end
assert(~isempty(outdirs),'Supply at least one analyzed directory.');
pool_clock=tic;
fprintf('[pool] Combining %d class directories for %s profiles.\n',numel(outdirs),profile_kind);
if ~exist(output_dir,'dir'), mkdir(output_dir); end
same_fields={'methods','datasets','starts','seed','xi','normalize_data', ...
    'max_time','inner_iters','inner_tolerance','check_interval','history', ...
    'trace_objective','gtol','ftol','xtol','stopping_rule','stop_tolerance', ...
    'profile_target','kkt_target','gamma_rule','gap_fraction', ...
    'rr2_profile','rr2_family','method_specs','halpern_safeguard'};
ids={}; costs=[]; targets=[]; best=[]; initial_gap=[]; no_observed_progress=[];
configs=cell(size(outdirs)); classes=[]; source_signature='';
gap_metric='not_applicable'; gap_source='not_applicable';
stop_tolerances=zeros(numel(outdirs),1); iteration_caps=stop_tolerances;
for d=1:numel(outdirs)
    m=load(fullfile(outdirs{d},'manifest.mat'),'cfg','source_signature');
    m.cfg=rr2_resolve_methods(m.cfg);
    configs{d}=m.cfg;
    assert(strcmp(m.cfg.stopping_rule,'projected_kkt_relative_v1') && ...
        strcmp(m.cfg.gamma_rule,'previous_correction_budget_v1'), ...
        'Do not mix archived change-based or old-gamma runs with this revision.');
    assert(numel(m.cfg.cases)==1,'Pool one class per directory.');
    stop_tolerances(d)=m.cfg.stop_tolerance;
    iteration_caps(d)=m.cfg.max_iters;
    c=load(fullfile(outdirs{d},'analysis_coverage.mat'),'coverage');
    assert(c.coverage.formal_batch_complete, ...
        'Finish the configured paired batch before formal pooling: %s',outdirs{d});
    if d==1
        reference=m.cfg; source_signature=m.source_signature;
    else
        for j=1:numel(same_fields)
            field=same_fields{j};
            assert(isfield(m.cfg,field) && isequaln(reference.(field),m.cfg.(field)), ...
                'Cannot pool different protocols: field %s.',field);
        end
        assert(strcmp(source_signature,m.source_signature),'Core source signatures differ.');
    end
    basename='performance_profile'; expected_target=m.cfg.profile_target;
    if ~strcmp(profile_kind,'primary')
        basename=[profile_kind,'_profile']; expected_target=profile_kind;
    end
    p=load(fullfile(outdirs{d},[basename,'.mat']));
    assert(isequal(p.methods,reference.methods),'Method order differs.');
    assert(strcmp(p.profile_target,expected_target) && ...
        strcmp(p.stopping_rule,m.cfg.stopping_rule) && p.stop_tolerance==m.cfg.stop_tolerance && ...
        strcmp(p.gamma_rule,m.cfg.gamma_rule),'Saved target/protocol does not match its manifest.');
    if strcmp(p.profile_target,'objective_gap')
        assert(isfield(p,'gap_metric') && ...
            strcmp(p.gap_metric,'unregularized_data_fit_half_squared_v1') && ...
            isfield(p,'gap_source') && strcmp(p.gap_source,'trace.fit'), ...
            'rr2_pool_profiles:GapMetric', ...
            ['Old, unlabelled, or differently defined objective-gap profiles cannot be pooled. ', ...
            'Run r4_analyze on %s to rebuild this profile from saved trace.fit; no solver rerun is required for reanalysis.'], ...
            outdirs{d});
        gap_metric=p.gap_metric; gap_source=p.gap_source;
    end
    if d==1, target_tolerance=p.target_tolerance;
    else, assert(p.target_tolerance==target_tolerance,'Profile target tolerance differs.'); end
    if isfield(p,'halpern_safeguard')
        assert(isequal(logical(p.halpern_safeguard),reference.halpern_safeguard), ...
            'Profile safeguard protocol differs from its manifest.');
    end
    ids=[ids;p.ids(:)]; costs=[costs;p.costs]; %#ok<AGROW>
    targets=[targets;p.targets(:)]; best=[best;p.best(:)]; %#ok<AGROW>
    initial_gap=[initial_gap;p.initial_gap(:)]; %#ok<AGROW>
    no_observed_progress=[no_observed_progress;p.no_observed_progress(:)]; %#ok<AGROW>
    classes=[classes,[m.cfg.cases.id]]; %#ok<AGROW>
end
assert(numel(unique(ids))==numel(ids), ...
    'Overlapping problem IDs: do not pool duplicate classes or hyperparameter studies.');
methods=reference.methods;
[method_styles,method_specs]=rr2_method_styles(methods,reference.history);
halpern_acceptance_mode='halpern_unchecked';
if reference.halpern_safeguard, halpern_acceptance_mode='halpern_periodic_safeguard'; end
[tau,rho,ratios]=r4_performance_profile(costs);
pooled=struct('ids',{ids},'methods',{methods},'costs',costs, ...
    'targets',targets,'best',best,'initial_gap',initial_gap, ...
    'no_observed_progress',no_observed_progress,'tau',tau,'rho',rho, ...
    'ratios',ratios,'classes',unique(classes),'source_directories',{outdirs}, ...
    'configs',{configs},'source_signature',source_signature,'method_specs',method_specs, ...
    'stopping_rule',reference.stopping_rule,'class_ids_in_order',classes, ...
    'profile_target',expected_target,'target_tolerance',target_tolerance, ...
    'gap_metric',gap_metric,'gap_source',gap_source,'kkt_objective','regularized_F_xi', ...
    'gamma_rule',reference.gamma_rule, ...
    'stop_tolerances',stop_tolerances,'iteration_caps',iteration_caps, ...
    'halpern_safeguard',reference.halpern_safeguard, ...
    'halpern_acceptance_mode',halpern_acceptance_mode);
save(fullfile(output_dir,'pooled_profile.mat'),'pooled');
method_table=struct2table(method_specs);
method_table.halpern_safeguard=[method_specs.is_halpern].' & reference.halpern_safeguard;
writetable(method_table,fullfile(output_dir,'pooled_methods.csv'));
protocol=table(reference.halpern_safeguard,{halpern_acceptance_mode}, ...
    {expected_target},target_tolerance,{reference.stopping_rule}, ...
    reference.stop_tolerance,{reference.gamma_rule},{gap_metric},{gap_source}, ...
    'VariableNames',{'halpern_safeguard','halpern_acceptance_mode','profile_target', ...
    'target_tolerance','stopping_rule','stop_tolerance','gamma_rule','gap_metric','gap_source'});
writetable(protocol,fullfile(output_dir,'pooled_protocol.csv'));
stopping_protocol=table(classes(:),stop_tolerances,iteration_caps, ...
    repmat(reference.max_time,numel(classes),1), ...
    'VariableNames',{'class_id','stop_tolerance','max_iters','max_time'});
writetable(stopping_protocol,fullfile(output_dir,'pooled_stopping_protocol.csv'));
tab=array2table(costs,'VariableNames',matlab.lang.makeValidName(methods));
tab.problem=ids; tab.target=targets;
tab.no_observed_progress=no_observed_progress;
tab.gap_metric=repmat({gap_metric},height(tab),1);
tab.gap_source=repmat({gap_source},height(tab),1);
writetable(tab,fullfile(output_dir,'pooled_time_to_target.csv'));
rr2_export_absolute(outdirs,fullfile(output_dir,'pooled_absolute_quality.csv'));
draw_profile(pooled,method_styles,1:numel(methods), ...
    fullfile(output_dir,'pooled_performance_profile.pdf'),'');
% Display-only panels retain the FULL set's best-time denominator and rho.
% They do not reselect targets or recompute profiles on a smaller method set.
% The sole default HC result is reused in every N/E/R panel without another
% run. Historical lists containing multiple HC labels retain their filters.
is_hc=strcmp({method_specs.family},'HC');
shared_hc=is_hc & (nnz(is_hc)==1);
for modification={'N','E','R'}
    included=~[method_specs.is_halpern] | shared_hc | ...
        strcmp({method_specs.modification},modification{1});
    draw_profile(pooled,method_styles,find(included), ...
        fullfile(output_dir,['pooled_performance_profile_',modification{1},'.pdf']), ...
        ['; ',modification{1},' panel (full-set time ratios)']);
end
fprintf('[pool] Wrote profiles to %s (%.1f s).\n',output_dir,toc(pool_clock));
end

function draw_profile(pooled,method_styles,included,filename,suffix)
fprintf('[pool] Exporting PDF: %s\n',filename);
methods=pooled.methods; tau=pooled.tau; rho=pooled.rho;
height=14+0.35*max(0,numel(included)-12);
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,20,height]);
ax=axes(fig); hold(ax,'on');
for s=reshape(included,1,[])
    style=method_styles(s);
    plot(ax,NaN,NaN,'Color',style.color,'LineStyle',style.line_style, ...
        'Marker',style.marker,'LineWidth',1.6,'DisplayName',style.label);
    stairs(ax,tau,rho(:,s),'LineWidth',1.6,'LineStyle',style.line_style, ...
        'Color',style.color,'HandleVisibility','off');
    markers=unique(round(linspace(1,numel(tau),min(10,numel(tau)))));
    plot(ax,tau(markers),rho(markers,s),'LineStyle','none','Marker',style.marker, ...
        'Color',style.color,'MarkerSize',4,'HandleVisibility','off');
end
set(ax,'XScale','log','FontSize',10); grid(ax,'on'); ylim(ax,[0,1.02]);
xlabel(ax,'Time ratio \tau');
if strcmp(pooled.profile_target,'kkt')
    ylabel(ax,'Fraction reaching the common regularized KKT tolerance');
    target_label=sprintf('KKT <= %.0e',pooled.target_tolerance);
else
    ylabel(ax,'Fraction reaching the best-observed data-fit gap target');
    target_label=sprintf('Unregularized data-fit gap fraction %.0e',pooled.target_tolerance);
end
legend(ax,'show','Interpreter','none','Location','southoutside', ...
    'NumColumns',min(4,numel(included)),'FontSize',9.5);
title(ax,sprintf('%s; %d trials; %d classes%s',target_label, ...
    numel(pooled.ids),numel(pooled.classes),suffix));
exportgraphics(fig,filename,'ContentType','vector');
close(fig);
end
