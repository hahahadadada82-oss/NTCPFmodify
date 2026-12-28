function report = r4a_endpoint_distributions(quality,methods,outdir,case_label,noisy)
%R4A_ENDPOINT_DISTRIBUTIONS Requested raw objective / noisy factor figures.
% No reference minimum, normalization or ridge term enters the objective
% distribution. Invalid/unavailable values are counted, never replaced by 0.
fields={'f_data_last_within_budget'};
labels={'Raw unregularized objective f_{data} = ||Y - X(U)||_F^2 / 2'};
write_figure(quality,methods,fields,labels,outdir, ...
    'all_methods_objective_distribution',case_label);
columns={'problem','dataset','start','method','status','kkt_success', ...
    'last_record_time','iterations_within_budget','f_data_last_within_budget'};
if noisy
    columns=[columns,{'factor_direction_error','factor_weight_error', ...
        'factor_recovery_available','factor_no_zero_columns','factor_recovery_endpoint'}];
    fields={'factor_direction_error','factor_weight_error'};
    labels={'Aligned normalized-factor direction error','Aligned component-weight relative error'};
    write_figure(quality,methods,fields,labels,outdir, ...
        'all_methods_factor_recovery_distribution',case_label);
end
writetable(quality(:,columns),fullfile(outdir,'endpoint_distribution_by_run.csv'));
summary=struct([]);
summary_fields={'f_data_last_within_budget'};
if noisy, summary_fields=[summary_fields,{'factor_direction_error','factor_weight_error'}]; end
for k=1:numel(methods)
    selected=strcmp(quality.method,methods{k});
    for j=1:numel(summary_fields)
        values=quality.(summary_fields{j})(selected);
        valid=isfinite(values) & values>=0;
        q=percentiles(values(valid),[0.25,0.5,0.75]);
        row=struct('method',methods{k},'metric',summary_fields{j}, ...
            'runs',numel(values),'finite_count',sum(valid), ...
            'unavailable_or_invalid_count',sum(~valid),'zero_count',sum(values==0), ...
            'q25',q(1),'median',q(2),'q75',q(3), ...
            'minimum',NaN,'maximum',NaN);
        if any(valid)
            row.minimum=min(values(valid)); row.maximum=max(values(valid));
        end
        if isempty(summary), summary=row; else, summary(end+1,1)=row; end %#ok<AGROW>
    end
end
summary=struct2table(summary);
writetable(summary,fullfile(outdir,'endpoint_distribution_summary.csv'));
report=struct('noisy',logical(noisy),'summary',summary, ...
    'objective','Raw f_data=0.5*||Y-X(U)||_F^2 at the last in-budget actual point.', ...
    'factor_policy','Noisy cases only; a shared component permutation and separate direction/weight errors.', ...
    'invalid_policy','Missing/nonfinite factor errors remain unavailable and are counted; no silent zero imputation.', ...
    'display_policy','A log-axis display floor is used only for exact zeros; CSV data remain unchanged.');
save(fullfile(outdir,'endpoint_distributions.mat'),'report','-v7');
end

function write_figure(quality,methods,fields,labels,outdir,key,case_label)
panels=numel(fields); h=max(13,5+0.56*numel(methods));
w=27; if panels>1, w=44; end
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2,2,w,h]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,1,panels,'TileSpacing','compact','Padding','compact');
for p=1:panels
    ax=nexttile(layout); hold(ax,'on');
    pool=quality.(fields{p}); positives=pool(isfinite(pool) & pool>0);
    floor_value=1e-16;
    if ~isempty(positives), floor_value=max(realmin,min(positives)/10); end
    ticklabels=cell(size(methods));
    for k=1:numel(methods)
        selected=strcmp(quality.method,methods{k});
        values=quality.(fields{p})(selected);
        succeeded=quality.kkt_success(selected);
        valid=isfinite(values) & values>=0;
        ticklabels{k}=sprintf('%s  [valid %d/%d; zero %d]', ...
            methods{k},sum(valid),numel(values),sum(values==0));
        spec=r4a_method_spec(methods{k}); id=spec.id;
        if spec.is_halpern, id=spec.halpern_method; end
        style=r4_method_style(id);
        if ~any(valid), continue; end
        offsets=linspace(-0.16,0.16,numel(values)).';
        accepted=valid & succeeded;
        failed=valid & ~succeeded;
        if any(accepted)
            scatter(ax,max(values(accepted),floor_value),k+offsets(accepted), ...
                16,style.color,'filled','MarkerFaceAlpha',0.45,'HandleVisibility','off');
        end
        if any(failed)
            scatter(ax,max(values(failed),floor_value),k+offsets(failed), ...
                18,style.color,'x','HandleVisibility','off');
        end
        q=percentiles(values(valid),[0.25,0.5,0.75]);
        plot(ax,max(q([1,3]),floor_value),[k,k],'-','Color',style.color,'LineWidth',3);
        plot(ax,max(q(2),floor_value),k,'ko','MarkerFaceColor','w','MarkerSize',5);
    end
    set(ax,'XScale','log','YDir','reverse','YTick',1:numel(methods), ...
        'YTickLabel',ticklabels,'TickLabelInterpreter','none','FontSize',9);
    ylim(ax,[0.5,numel(methods)+0.5]); grid(ax,'on');
    if isempty(positives), xlim(ax,[floor_value/2,floor_value*2]); end
    xlabel(ax,labels{p},'Interpreter','tex');
    title(ax,{'Filled: KKT reached; x: KKT not reached; bar: IQR; circle: median', ...
        sprintf('Zeros shown at %.3g; unavailable/invalid values counted in CSV',floor_value)}, ...
        'FontSize',9,'Interpreter','none');
end
title(layout,{'Endpoint distributions',case_label},'Interpreter','none','FontSize',10);
exportgraphics(fig,fullfile(outdir,[key,'.pdf']),'ContentType','vector');
end

function values=percentiles(x,probabilities)
x=sort(x(:)); values=NaN(size(probabilities));
if isempty(x), return; end
for j=1:numel(probabilities)
    at=1+(numel(x)-1)*probabilities(j); lo=floor(at); hi=ceil(at);
    values(j)=x(lo)+(at-lo)*(x(hi)-x(lo));
end
end
