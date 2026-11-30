function pooled = rr2_pool_profiles(outdirs,output_dir)
%RR2_POOL_PROFILES Pool classwise profiles without copying or changing runs.
% Requires r4_analyze to have completed for every supplied directory.
% Only homogeneous solver/objective protocols may be pooled. Per-class
% iteration ceilings and epsilon_1 may differ by class as in the paper.
if ischar(outdirs) || isstring(outdirs), outdirs=cellstr(outdirs); end
assert(~isempty(outdirs),'Supply at least one analyzed directory.');
if ~exist(output_dir,'dir'), mkdir(output_dir); end
same_fields={'methods','datasets','starts','seed','xi','normalize_data', ...
    'max_time','inner_iters','inner_tolerance','check_interval','history', ...
    'trace_objective','gtol','ftol','xtol','stopping_rule','gap_fraction', ...
    'rr2_profile','rr2_family','method_specs','halpern_safeguard'};
ids={}; costs=[]; targets=[]; best=[]; initial_gap=[]; no_observed_progress=[];
configs=cell(size(outdirs)); classes=[]; source_signature='';
stop_tolerances=zeros(numel(outdirs),1); iteration_caps=stop_tolerances;
for d=1:numel(outdirs)
    m=load(fullfile(outdirs{d},'manifest.mat'),'cfg','source_signature');
    m.cfg=rr2_resolve_methods(m.cfg);
    configs{d}=m.cfg;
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
        if m.cfg.stop_tolerance ~= reference.stop_tolerance
            % The only varying tolerance protocol pooled here is the
            % paper's classwise rule; every method within a class shares it.
            assert(strcmp(m.cfg.rr2_suite,'paper') && strcmp(reference.rr2_suite,'paper') && ...
                m.cfg.stop_tolerance==paper_tolerance(m.cfg.cases.id) && ...
                reference.stop_tolerance==paper_tolerance(reference.cases.id), ...
                'Different stopping tolerances are not the declared paper classwise protocol.');
        end
    end
    p=load(fullfile(outdirs{d},'performance_profile.mat'));
    assert(isequal(p.methods,reference.methods),'Method order differs.');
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
    'stop_tolerances',stop_tolerances,'iteration_caps',iteration_caps, ...
    'halpern_safeguard',reference.halpern_safeguard, ...
    'halpern_acceptance_mode',halpern_acceptance_mode);
save(fullfile(output_dir,'pooled_profile.mat'),'pooled');
method_table=struct2table(method_specs);
method_table.halpern_safeguard=[method_specs.is_halpern].' & reference.halpern_safeguard;
writetable(method_table,fullfile(output_dir,'pooled_methods.csv'));
protocol=table(reference.halpern_safeguard,{halpern_acceptance_mode}, ...
    'VariableNames',{'halpern_safeguard','halpern_acceptance_mode'});
writetable(protocol,fullfile(output_dir,'pooled_protocol.csv'));
stopping_protocol=table(classes(:),stop_tolerances,iteration_caps, ...
    repmat(reference.max_time,numel(classes),1), ...
    'VariableNames',{'class_id','stop_tolerance','max_iters','max_time'});
writetable(stopping_protocol,fullfile(output_dir,'pooled_stopping_protocol.csv'));
tab=array2table(costs,'VariableNames',matlab.lang.makeValidName(methods));
tab.problem=ids; tab.target=targets;
tab.no_observed_progress=no_observed_progress;
writetable(tab,fullfile(output_dir,'pooled_time_to_target.csv'));
rr2_export_absolute(outdirs,fullfile(output_dir,'pooled_absolute_quality.csv'));
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,17.8,14]);
ax=axes(fig); hold(ax,'on');
for s=1:numel(methods)
    style=method_styles(s);
    stairs(ax,tau,rho(:,s),'LineWidth',1.6,'LineStyle',style.line_style, ...
        'Color',style.color,'DisplayName',methods{s});
    markers=unique(round(linspace(1,numel(tau),min(10,numel(tau)))));
    plot(ax,tau(markers),rho(markers,s),'LineStyle','none','Marker',style.marker, ...
        'Color',style.color,'MarkerSize',4,'HandleVisibility','off');
end
set(ax,'XScale','log','FontSize',10); grid(ax,'on'); ylim(ax,[0,1.02]);
xlabel(ax,'Time ratio \tau'); ylabel(ax,'Fraction reaching the common target');
legend(ax,'show','Interpreter','none','Location','southoutside', ...
    'NumColumns',min(4,numel(methods)),'FontSize',9.5);
title(ax,sprintf('%d complete paired trials; %d classes',numel(ids),numel(unique(classes))));
exportgraphics(fig,fullfile(output_dir,'pooled_performance_profile.pdf'),'ContentType','vector');
close(fig);
end

function value=paper_tolerance(class_id)
value=1e-8;
if ismember(class_id,[1,2]), value=1e-6; end
end
