function report = r4a_endpoint_distributions(quality,methods,outdir,noisy)
%R4A_ENDPOINT_DISTRIBUTIONS Save raw objective and noisy-factor distribution data.
% No reference minimum, normalization or ridge term enters the objective
% distribution. Invalid/unavailable values are counted, never replaced by 0.
columns={'problem','dataset','start','method','status','kkt_success', ...
    'last_record_time','iterations_within_budget','f_data_last_within_budget'};
if noisy
    columns=[columns,{'factor_direction_error','factor_weight_error', ...
        'factor_recovery_available','factor_no_zero_columns','factor_recovery_endpoint'}];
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

function values=percentiles(x,probabilities)
x=sort(x(:)); values=NaN(size(probabilities));
if isempty(x), return; end
for j=1:numel(probabilities)
    at=1+(numel(x)-1)*probabilities(j); lo=floor(at); hi=ceil(at);
    values(j)=x(lo)+(at-lo)*(x(hi)-x(lo));
end
end
