function output = rr2_plot_history(quality,histories,methods,styles,cfg,plotdir)
%RR2_PLOT_HISTORY Plot only genuinely saved accepted-point diagnostics.
% Called by rr2_plot_accuracy. No solver or factor matching is performed.
% Fixed references use all selected saved starts of the SAME tensor within
% the budget. They are best-observed values, not optimal objective values.
% Each trajectory is supported only by its actual recorded axis range.
fields={'kkt_rel','kkt_rel_direct','factor_direction_error','factor_weight_error','factor_error_legacy'};
coverage=struct([]);
for k=1:height(quality)
    row.problem=quality.problem{k}; row.method=quality.method{k};
    row.class_id=quality.class_id(k); row.dataset=quality.dataset(k);
    row.start=quality.start(k); row.accepted_points=0; row.iteration_points=0;
    h=histories{k};
    if ~isempty(h)
        row.accepted_points=numel(h.t);
        row.iteration_points=sum(isfinite(h.iter) & h.iter>=0 & h.iter==fix(h.iter));
    end
    for j=1:numel(fields)
        count=0; present=false;
        if ~isempty(h), count=sum(isfinite(h.(fields{j})) & h.(fields{j})>=0); end
        if ~isempty(h), present=any(strcmp(h.recorded_fields,fields{j})); end
        row.(['n_',fields{j}])=count;
        row.(['has_',fields{j}])=present;
    end
    coverage(k)=row; %#ok<AGROW>
end
coverage=struct2table(coverage);
writetable(coverage,fullfile(plotdir,'recorded_history_coverage.csv'));
missing=any(~coverage.has_kkt_rel | (quality.has_true_factors & ...
    (~coverage.has_factor_error_legacy | ~coverage.has_factor_direction_error | ~coverage.has_factor_weight_error)));
if missing
    warning('RR2:MissingHistory', ...
        ['Some selected runs lack saved factor/KKT histories. Missing panels remain ', ...
        'unavailable; no history is inferred from final metrics. See recorded_history_coverage.csv.']);
end
figures={}; references=struct([]); summary=struct([]); ref_count=0;
scopes=unique([quality.class_id,quality.dataset],'rows');
for p=1:size(scopes,1)
    c=scopes(p,1); dataset=scopes(p,2);
    all_ix=find(quality.class_id==c & quality.dataset==dataset);
    plot_ix=all_ix(quality.complete_pair(all_ix));
    [fref,nf]=fixed_reference(histories,all_ix,'fit',2);
    [eref,ne]=fixed_reference(histories,all_ix,'factor_error_legacy',1);
    ref_count=ref_count+1;
    references(ref_count).class_id=c; references(ref_count).dataset=dataset; %#ok<AGROW>
    references(ref_count).f_reference_full_squared=fref;
    references(ref_count).e_reference_legacy=eref;
    references(ref_count).n_f_reference_points=nf;
    references(ref_count).n_e_reference_points=ne;
    references(ref_count).n_saved_runs=numel(all_ix);
    references(ref_count).n_complete_pair_runs=numel(plot_ix);
    references(ref_count).methods=strjoin(methods,',');
    if isempty(plot_ix), continue; end
    maximum_iteration=0;
    for k=reshape(plot_ix,1,[])
        h=histories{k}; if isempty(h), continue; end
        valid=isfinite(h.iter) & h.iter>=0 & h.iter==fix(h.iter);
        if any(valid), maximum_iteration=max(maximum_iteration,max(h.iter(valid))); end
    end
    time_grid=rr2_time_grid(histories,plot_ix,cfg.max_time);
    iteration_grid=unique(round(linspace(0,maximum_iteration,min(301,maximum_iteration+1))));
    grids={iteration_grid,time_grid}; axis_names={'iteration','time'};
    prefix=sprintf('class_%02d_dataset_%03d_',c,dataset);
    groups={ ...
        {'legacy_f_gap','legacy_e_gap'}, 'comparison_gaps', ...
        {'Full squared data residual - fixed reference','Legacy factor error - fixed reference'}; ...
        {'relative_fit_change'}, 'relative_fit_change', ...
        {'Relative fit change between accepted records'}; ...
        {'kkt_rel'}, 'recorded_kkt', ...
        {'Online normalized KKT residual (regularized)'}; ...
        {'kkt_rel_direct'}, 'recorded_kkt_direct_validation', ...
        {'Offline direct KKT validation at recorded points'}; ...
        {'factor_direction_error','factor_weight_error'}, 'recorded_factor_errors', ...
        {'Shared-permutation factor direction error','Component weight error'}};
    if ~any(quality.has_true_factors(all_ix))
        groups{1,1}={'legacy_f_gap'};
        groups{1,3}={'Full squared data residual - fixed reference'};
    end
    for g=1:size(groups,1)
        metrics=groups{g,1}; labels=groups{g,3};
        if g>=3 && ~has_recorded_metric(histories,plot_ix,metrics), continue; end
        fig=figure('Color','w','Visible','off','Units','centimeters', ...
            'Position',[2,2,24,9*numel(metrics)+3]);
        layout=tiledlayout(fig,numel(metrics),2,'TileSpacing','compact','Padding','compact');
        for j=1:numel(metrics)
            for a=1:2
                grid=grids{a}; values=NaN(numel(plot_ix),numel(grid));
                for k=1:numel(plot_ix)
                    h=histories{plot_ix(k)};
                    if isempty(h), continue; end
                    series=metric_series(h,metrics{j},fref,eref);
                    if a==1, x=h.iter; else, x=h.t; end
                    values(k,:)=recorded_previous(x,series,grid,a==1);
                end
                ax=nexttile(layout); hold(ax,'on'); any_finite=false;
                floor_value=plot_floor(values);
                for s=1:numel(methods)
                    ix=find(strcmp(quality.method(plot_ix),methods{s}));
                    [q,n]=quantiles(values(ix,:));
                    draw_quantiles(ax,grid,q,styles(s),styles(s).label,floor_value);
                    any_finite=any_finite || any(n>0);
                    for t=1:numel(grid)
                        entry.class_id=c; entry.dataset=dataset; entry.method=methods{s};
                        entry.metric=metrics{j}; entry.axis=axis_names{a}; entry.coordinate=grid(t);
                        entry.n_paired=numel(ix); entry.n_observed=n(t);
                        entry.q25=q(1,t); entry.median=q(2,t); entry.q75=q(3,t);
                        entry.display_floor=floor_value;
                        summary(end+1)=entry; %#ok<AGROW>
                    end
                end
                set(ax,'YScale','log','FontSize',10.5,'LineWidth',0.8); grid_on(ax);
                if a==1
                    xlabel(ax,'Recorded solver iteration (method-specific)');
                    if maximum_iteration>0, xlim(ax,[0,maximum_iteration]); end
                else
                    xlabel(ax,'Solver elapsed time (s)'); xlim(ax,[0,cfg.max_time]);
                end
                ylabel(ax,labels{j});
                title(ax,sprintf('Class %d, tensor %d: median and IQR',c,dataset));
                if ~any_finite
                    text(ax,0.5,0.5,'No recorded history for this panel', ...
                        'Units','normalized','HorizontalAlignment','center','FontSize',10);
                end
                if j==1 && a==1
                    legend(ax,'show','Interpreter','none','Location','southoutside', ...
                        'NumColumns',min(3,numel(methods)),'FontSize',9);
                end
            end
        end
        name=fullfile(plotdir,[prefix,groups{g,2},'.pdf']);
        exportgraphics(fig,name,'ContentType','vector'); close(fig);
        figures{end+1}=name; %#ok<AGROW>
    end
end
writetable(struct2table(references),fullfile(plotdir,'fixed_comparison_references.csv'));
if ~isempty(summary)
    writetable(struct2table(summary),fullfile(plotdir,'recorded_history_summary.csv'));
end
policy={ ...
    'Only genuinely stored accepted-point fields are used; no factor/KKT history is reconstructed from final metrics.', ...
    'Fit values prefer trace.fit_direct when present, otherwise trace.fit; direct values are offline validation at the unchanged recorded solver timestamps.', ...
    'The legacy f curve uses twice the selected fit, the FULL squared data residual; the absolute accuracy plot uses HALF squared residual.', ...
    'Each fixed f/e reference is the minimum finite recorded value across the selected saved methods and starts of the SAME tensor within cfg.max_time.', ...
    'References are best-observed comparison values, not certified minima; they do not vary with iteration or time.', ...
    'Legacy e uses only trace.factor_error_legacy; shared-permutation direction and weight errors are displayed separately.', ...
    'Relative change is abs((fit_current-fit_previous)/fit_current) between actual stored accepted records; it is not a per-sweep trace when checkpoints are spaced.', ...
    'When native iteration IDs are available, repeated records of the same returned iteration are compared with the preceding distinct iteration, not with each other.', ...
    'Relative-fit change is a legacy diagnostic, not the current KKT stopping test; zero change over zero current fit gives zero, and a positive change over zero gives Inf.', ...
    'Iteration axes use the recorded native solver index; an iteration need not represent equal work across methods.', ...
    'The common time display grid includes real first/last timestamps and sampled recorded times so sub-grid short runs remain visible; no synthetic t=0 observation is inserted.', ...
    'Previous-value display is restricted to each run''s recorded axis range; values beyond its final record remain NaN on both time and iteration axes.', ...
    'Missing/nonfinite metric values remain gaps; stopped or failed runs are never prolonged by repeating the final value.', ...
    'CSV n_observed records the actual contributing count at every time/iteration coordinate; it can decrease as histories end.', ...
    'The primary KKT trajectory uses the unchanged online trace.kkt_rel; its monitoring cost is included in solver time.', ...
    'The separately labelled trace.kkt_rel_direct validation and factor diagnostics are computed offline at saved points; their computation is not presented as solver time or earlier online target attainment.', ...
    'Only complete selected-method pairs enter trajectory quantiles; fixed references include all selected saved histories in that tensor scope.', ...
    'CSV quantiles retain zeros; log plots place exact zeros at a reported positive display floor.'};
fid=fopen(fullfile(plotdir,'recorded_history_policy.txt'),'w');
assert(fid>=0,'Cannot write history policy.'); guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
for k=1:numel(policy), fprintf(fid,'%s\n',policy{k}); end
output=struct('figures',{figures},'reference_scope','selected methods / fixed tensor / all saved starts', ...
    'has_missing_histories',missing,'policy',{policy});
end

function [value,n]=fixed_reference(histories,indices,field,scale)
value=NaN; n=0;
for k=reshape(indices,1,[])
    h=histories{k}; if isempty(h), continue; end
    v=scale*h.(field); v=v(isfinite(v) & v>=0); n=n+numel(v);
    if ~isempty(v)
        if isnan(value), value=min(v); else, value=min(value,min(v)); end
    end
end
end

function yes=has_recorded_metric(histories,indices,fields)
yes=false;
for k=reshape(indices,1,[])
    h=histories{k}; if isempty(h), continue; end
    for j=1:numel(fields)
        v=h.(fields{j}); yes=yes || any(isfinite(v) & v>=0);
    end
end
end

function values=metric_series(h,metric,fref,eref)
switch metric
    case 'legacy_f_gap', values=2*h.fit-fref;
    case 'legacy_e_gap', values=h.factor_error_legacy-eref;
    case 'relative_fit_change'
        values=NaN(size(h.fit));
        if numel(values)>1
            if all(isfinite(h.iter)) && all(diff(h.iter)>=0)
                previous=0;
                for k=2:numel(values)
                    if h.iter(k)>h.iter(k-1), previous=k-1; end
                    if previous>0, values(k)=relative_fit_change(h.fit(k),h.fit(previous)); end
                end
            else
                values(2:end)=relative_fit_change(h.fit(2:end),h.fit(1:end-1));
            end
        end
    otherwise, values=h.(metric);
end
end

function values=relative_fit_change(current,previous)
change=abs(current-previous);
values=change./current;
values(current==0 & change==0)=0;
end

function values=recorded_previous(x,y,grid,is_iteration)
values=NaN(size(grid)); valid=isfinite(x) & x>=0;
if is_iteration, valid=valid & x==fix(x); end
x=x(valid); y=y(valid); y(~isfinite(y) | y<0)=NaN;
if isempty(x) || any(diff(x)<0), return; end
[x,last]=unique(x,'last'); y=y(last);
if numel(x)==1
    values(grid==x)=y;
else
    values=interp1(x,y,grid,'previous',NaN);
end
end

function [q,n]=quantiles(values)
q=NaN(3,size(values,2)); n=sum(isfinite(values),1); probabilities=[0.25,0.5,0.75];
for k=1:size(values,2)
    v=sort(values(isfinite(values(:,k)),k));
    if isempty(v), continue; end
    for j=1:3
        p=1+(numel(v)-1)*probabilities(j); lo=floor(p); hi=ceil(p);
        q(j,k)=v(lo)+(p-lo)*(v(hi)-v(lo));
    end
end
end

function value=plot_floor(values)
v=values(isfinite(values) & values>0); value=1e-16;
if ~isempty(v), value=min(v)/10; if value<=0, value=min(v); end, end
end

function draw_quantiles(ax,x,q,style,label,floor_value)
valid=all(isfinite(q),1); changes=diff([false,valid,false]);
first=find(changes==1); last=find(changes==-1)-1;
for k=1:numel(first)
    ix=first(k):last(k); lo=max(q(1,ix),floor_value); hi=max(q(3,ix),floor_value);
    fill(ax,[x(ix),fliplr(x(ix))],[lo,fliplr(hi)],style.color, ...
        'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
end
y=q(2,:); y(isfinite(y) & y<floor_value)=floor_value;
markers=unique(round(linspace(1,numel(x),min(10,numel(x)))));
plot(ax,x,y,'Color',style.color,'LineStyle',style.line_style, ...
    'Marker',style.marker,'MarkerIndices',markers,'MarkerSize',3.5, ...
    'LineWidth',1.5,'DisplayName',label);
end

function grid_on(ax)
grid(ax,'on');
end
