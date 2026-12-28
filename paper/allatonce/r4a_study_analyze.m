function report = r4a_study_analyze(plan)
%R4A_STUDY_ANALYZE Pool paired KKT profiles and case-labelled study tables.
% Raw endpoint objectives are never pooled into an unlabelled cross-case
% distribution. Inner sensitivity uses a fixed common-success subset for
% time comparisons and reports full-sample KKT success beside it.
destination=fullfile(plan.stage_directory,'summary');
if ~isfolder(destination), mkdir(destination); end
quality=table(); summaries=table(); guard=table(); guard_runs=table();
profiles=struct('key',{},'costs',{},'methods',{},'ids',{},'case_ids',{},'q',{},'delta',{},'guarded',{},'rank',{});
for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg;
    if strcmp(job.operation,'median'), continue; end
    quality=append_file(quality,fullfile(cfg.output_dir,'quality_by_run.csv'),cfg);
    summaries=append_file(summaries,fullfile(cfg.output_dir,'quality_summary.csv'),cfg);
    guard=append_file(guard,fullfile(cfg.output_dir,'safeguard_summary.csv'),cfg);
    guard_runs=append_file(guard_runs,fullfile(cfg.output_dir,'safeguard_by_run.csv'),cfg);
    filename=fullfile(cfg.output_dir,'all_methods_kkt_profile.mat');
    if ~isfile(filename), continue; end
    p=load(filename,'costs','methods','ids');
    key=sprintf('R%d_q%d_inner%s_guard%d',cfg.cases.rank,cfg.check_interval, ...
        tag(cfg.inner_tolerance),cfg.halpern_safeguard);
    index=find(strcmp({profiles.key},key),1);
    if isempty(index)
        index=numel(profiles)+1;
        profiles(index)=struct('key',key,'costs',p.costs,'methods',{p.methods}, ...
            'ids',{{}},'case_ids',cfg.study_case_id,'q',cfg.check_interval, ...
            'delta',cfg.inner_tolerance,'guarded',cfg.halpern_safeguard,'rank',cfg.cases.rank);
    else
        assert(isequal(profiles(index).methods,p.methods),'R4A:StudyProfileMethods', ...
            'Only profiles with the same displayed methods may be pooled.');
        profiles(index).costs=[profiles(index).costs;p.costs]; %#ok<AGROW>
        profiles(index).case_ids(end+1)=cfg.study_case_id;
    end
    labelled=cellfun(@(id)[cfg.study_case_tag,'__',id],cellstr(string(p.ids(:))), ...
        'UniformOutput',false);
    profiles(index).ids=[profiles(index).ids;labelled];
end
if ~isempty(quality), writetable(quality,fullfile(destination,'all_cases_quality_by_run.csv')); end
if ~isempty(summaries), writetable(summaries,fullfile(destination,'all_cases_quality_summary.csv')); end
if ~isempty(guard), writetable(guard,fullfile(destination,'all_cases_safeguard_summary.csv')); end
if ~isempty(guard_runs), writetable(guard_runs,fullfile(destination,'all_cases_safeguard_by_run.csv')); end
for k=1:numel(profiles)
    name='pooled_kkt_profile';
    if numel(profiles)>1, name=[name,'_',profiles(k).key]; end
    plot_profile(profiles(k),fullfile(destination,name),plan.stage);
end
if strcmp(plan.stage,'inner') && ~isempty(quality)
    planned_deltas=unique(arrayfun(@(j)j.cfg.inner_tolerance,plan.jobs));
    sensitivity=inner_summary(quality,planned_deltas);
    writetable(sensitivity,fullfile(destination,'inner_sensitivity_summary.csv'));
    plot_inner(sensitivity,destination);
end
if strcmp(plan.stage,'rank25')
    rank_comparison(plan,summaries,destination);
end
report=struct('directory',destination,'profile_groups',numel(profiles), ...
    'available_quality_rows',height(quality),'available_guard_rows',height(guard), ...
    'scope','Completed paired data only; missing stage jobs are not algorithm failures.');
save(fullfile(destination,'study_analysis.mat'),'report','-v7');
fprintf('[study summary] %s\n',destination);
end

function combined=append_file(combined,filename,cfg)
if ~isfile(filename), return; end
current=readtable(filename,'TextType','string');
if isempty(current), return; end
n=height(current);
current.study_case_id=repmat(cfg.study_case_id,n,1);
current.study_case_tag=repmat(string(cfg.study_case_tag),n,1);
current.study_rank=repmat(cfg.cases.rank,n,1);
current.study_inner_tolerance=repmat(cfg.inner_tolerance,n,1);
current.study_guarded=repmat(cfg.halpern_safeguard,n,1);
current.study_check_interval=repmat(cfg.check_interval,n,1);
if isempty(combined), combined=current; else, combined=[combined;current]; end
end

function plot_profile(profile,prefix,stage)
[tau,rho,ratios]=r4_performance_profile(profile.costs);
costs=profile.costs; methods=profile.methods; ids=profile.ids;
success_fraction=mean(isfinite(costs),1); %#ok<NASGU>
case_ids=unique(profile.case_ids,'stable'); %#ok<NASGU>
policy=['Time to the same regularized KKT target, normalized per paired problem. ', ...
    'All-failed pairs remain in the denominator; graph ends at tau=100. ', ...
    'Success table counts every finite hit, including ratios beyond the displayed range.']; %#ok<NASGU>
save([prefix,'.mat'],'tau','rho','ratios','costs','methods','ids','case_ids','success_fraction','policy','-v7');
summary=table(string(methods(:)),sum(isfinite(costs),1).', ...
    repmat(size(costs,1),numel(methods),1),success_fraction(:), ...
    'VariableNames',{'method','kkt_successes','paired_problems','kkt_success_fraction'});
writetable(summary,[prefix,'_success.csv']);
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 28 22]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on');
for k=1:numel(methods)
    style=method_style(methods{k});
    stairs(ax,tau,rho(:,k),'Color',style.color,'LineStyle',style.line_style, ...
        'LineWidth',1.5,'DisplayName',methods{k});
end
set(ax,'XScale','log','FontSize',10); xlim(ax,[1 100]); ylim(ax,[0 1.02]); grid(ax,'on');
xlabel(ax,'Time ratio \tau'); ylabel(ax,'Fraction reaching the common KKT tolerance');
title(ax,{['Pooled KKT performance: ',stage],sprintf( ...
    '%d cases; %d paired problems; rank %d; guard=%d, q=%d; inner %.4g', ...
    numel(case_ids),size(costs,1),profile.rank,profile.guarded,profile.q,profile.delta)}, ...
    'Interpreter','none');
legend(ax,'show','Location','southoutside','NumColumns',3,'Interpreter','none','FontSize',9);
exportgraphics(fig,[prefix,'.pdf'],'ContentType','vector');
end

function result=inner_summary(Q,planned_deltas)
rows=struct([]); cases=unique(Q.study_case_id).';
for c=cases
    subset=Q(Q.study_case_id==c,:); methods=unique(string(subset.method),'stable');
    deltas=sort(planned_deltas);
    for m=1:numel(methods)
        selected=subset(string(subset.method)==methods(m),:);
        common={};
        for d=1:numel(deltas)
            part=selected(selected.study_inner_tolerance==deltas(d),:);
            success=to_logical(part.kkt_success) & isfinite(part.time_to_kkt);
            ids=cellstr(string(part.problem(success)));
            if d==1, common=ids; else, common=intersect(common,ids,'stable'); end
        end
        for d=1:numel(deltas)
            part=selected(selected.study_inner_tolerance==deltas(d),:);
            success=to_logical(part.kkt_success) & isfinite(part.time_to_kkt);
            times=part.time_to_kkt(ismember(cellstr(string(part.problem)),common));
            qt=quartiles(times); qf=quartiles(part.f_data_last_within_budget);
            row=struct('case_id',c,'method',char(methods(m)), ...
                'inner_tolerance',deltas(d),'pairs',height(part), ...
                'kkt_success_count',sum(success),'kkt_success_fraction',mean(success), ...
                'common_success_pairs',numel(common), ...
                'common_time_q25',qt(1),'common_time_median',qt(2),'common_time_q75',qt(3), ...
                'f_data_q25',qf(1),'f_data_median',qf(2),'f_data_q75',qf(3));
            if isempty(rows), rows=row; else, rows(end+1,1)=row; end %#ok<AGROW>
        end
    end
end
result=struct2table(rows);
end

function plot_inner(T,destination)
for c=unique(T.case_id).'
    subset=T(T.case_id==c,:); methods=unique(string(subset.method),'stable');
    fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 30 12]);
    cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
    layout=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
    fields={'kkt_success_fraction','common_time_median','f_data_median'};
    labels={'KKT success fraction (all pairs)','Time to KKT (fixed common-success pairs)', ...
        'Raw endpoint data-fit median (all finite endpoints)'};
    for panel=1:3
        ax=nexttile(layout); hold(ax,'on');
        for m=1:numel(methods)
            part=subset(string(subset.method)==methods(m),:);
            [x,order]=sort(part.inner_tolerance); y=part.(fields{panel})(order);
            style=method_style(char(methods(m)));
            plot(ax,x,y,'Color',style.color,'LineStyle',style.line_style, ...
                'Marker',style.marker,'LineWidth',1.4,'DisplayName',char(methods(m)));
        end
        set(ax,'XScale','log','FontSize',9); grid(ax,'on'); xlabel(ax,'Inner relative-update threshold');
        ylabel(ax,labels{panel});
        if panel==1, ylim(ax,[0 1.02]); end
        if panel==2, set(ax,'YScale','log'); end
        if panel==3
            positive=subset.f_data_median(isfinite(subset.f_data_median));
            if ~isempty(positive) && all(positive>0), set(ax,'YScale','log'); end
        end
    end
    title(layout,sprintf('Case C%02d: fixed data/starts, q, cap and outer KKT tolerance',c),'Interpreter','none');
    legend(ax,'show','Location','southoutside','Interpreter','none','FontSize',8);
    exportgraphics(fig,fullfile(destination,sprintf('C%02d_inner_sensitivity.pdf',c)),'ContentType','vector');
    clear cleanup;
end
end

function rank_comparison(plan,current,destination)
combined=current;
for id=unique([plan.jobs.case_id])
    main=dir(fullfile(plan.root_directory,'03_main',sprintf('C%02d_*',id)));
    guarded=dir(fullfile(plan.root_directory,'02_safeguard',sprintf('q%03d',plan.protocol.check_interval),sprintf('C%02d_*',id)));
    entries=[main(:);guarded(:)];
    for k=1:numel(entries)
        directory=fullfile(entries(k).folder,entries(k).name);
        if ~entries(k).isdir || ~isfile(fullfile(directory,'manifest.mat')), continue; end
        saved=load(fullfile(directory,'manifest.mat'),'cfg'); cfg=saved.cfg;
        combined=append_file(combined,fullfile(directory,'quality_summary.csv'),cfg);
    end
end
if ~isempty(combined)
    writetable(combined,fullfile(destination,'rank_comparison_summary.csv'));
end
end

function q=quartiles(x)
x=sort(x(isfinite(x))); q=NaN(1,3);
if isempty(x), return; end
positions=1+(numel(x)-1)*[.25 .5 .75];
for k=1:3
    lo=floor(positions(k)); hi=ceil(positions(k));
    q(k)=x(lo)+(positions(k)-lo)*(x(hi)-x(lo));
end
end

function result=to_logical(x)
if islogical(x), result=x;
elseif isnumeric(x), result=isfinite(x) & x~=0;
else, result=ismember(lower(string(x)),["true","1"]); end
end

function style=method_style(method)
spec=r4a_method_spec(method);
if spec.is_halpern, style=r4_method_style(spec.halpern_method);
else, style=r4_method_style(spec.id); end
end

function result=tag(x)
result=strrep(strrep(sprintf('%.12g',x),'.','p'),'-','m');
end
