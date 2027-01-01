function summary = paper_paired_summary(result_dir)
%PAPER_PAIRED_SUMMARY Matched-start timing and endpoint comparisons.
% Each row compares one accelerated method with a baseline on the SAME
% tensor and start. Endpoint comparisons include runs that miss the KKT
% threshold; KKT timing ratios include joint hits only.
file=fullfile(result_dir,'quality_by_run.csv');
Q=readtable(file,'TextType','string');
methods=unique(string(Q.method),'stable');
baselines=intersect(["AHALS","HER","GN","L-BFGS-B"],methods,'stable');
variants=methods(startsWith(methods,"AHALS-"));
rows=struct([]);
for method=reshape(variants,1,[])
    acc=Q(string(Q.method)==method,:);
    for baseline=reshape(baselines,1,[])
        ctrl=Q(string(Q.method)==baseline,:);
        [~,ia,ib]=intersect(string(acc.problem),string(ctrl.problem),'stable');
        a=acc(ia,:); b=ctrl(ib,:);
        assert(all(a.dataset==b.dataset & a.start==b.start),'Paper:Pairing','Pair identifiers differ.');
        hit_a=valid_hit(a); hit_b=valid_hit(b); joint=hit_a&hit_b;
        time_a=a.last_record_time; time_b=b.last_record_time;
        f_a=a.f_data_last_within_budget; f_b=b.f_data_last_within_budget;
        valid_t=isfinite(time_a)&isfinite(time_b)&time_a>=0&time_b>=0;
        valid_f=isfinite(f_a)&isfinite(f_b)&f_a>=0&f_b>=0;
        joint_end=valid_t&valid_f;
        relative=valid_f&f_b>0;
        row=struct('method',method,'baseline',baseline,'paired_runs',height(a), ...
            'method_hits',sum(hit_a),'baseline_hits',sum(hit_b),'joint_hits',sum(joint), ...
            'median_kkt_ratio_baseline_over_method',ratio(b.time_to_kkt(joint),a.time_to_kkt(joint)), ...
            'joint_finite_endpoint_times',sum(valid_t), ...
            'median_end_time_method',finite_median(time_a), ...
            'median_end_time_baseline',finite_median(time_b), ...
            'median_end_ratio_baseline_over_method',ratio(time_b(valid_t),time_a(valid_t)), ...
            'earlier_end_pairs',sum(valid_t & time_a<time_b), ...
            'joint_finite_endpoint_objectives',sum(valid_f), ...
            'strictly_lower_endpoint_f_pairs',sum(valid_f & f_a<f_b), ...
            'earlier_and_no_worse_endpoint_f_pairs',sum(joint_end & time_a<time_b & f_a<=f_b), ...
            'median_relative_endpoint_f_change',finite_median((f_a(relative)-f_b(relative))./f_b(relative)), ...
            'median_endpoint_f_among_method_hits',finite_median(f_a(hit_a)), ...
            'median_endpoint_f_among_baseline_hits',finite_median(f_b(hit_b)), ...
            'method_direction_defined',sum(isfinite(a.factor_direction_error)), ...
            'baseline_direction_defined',sum(isfinite(b.factor_direction_error)));
        if isempty(rows), rows=row; else, rows(end+1,1)=row; end %#ok<AGROW>
    end
end
summary=table();
if ~isempty(rows)
    summary=struct2table(rows);
    writetable(summary,fullfile(result_dir,'paper_paired_endpoint_summary.csv'));
end
end

function ok=valid_hit(T)
k=T.kkt_success;
if islogical(k) || isnumeric(k)
    flag=k==1;
else
    flag=ismember(lower(string(k)),["true","1"]);
end
ok=flag & isfinite(T.time_to_kkt) & T.time_to_kkt>=0;
end

function med=ratio(n,d)
r=NaN(size(d));
positive=isfinite(n)&isfinite(d)&d>0;
r(positive)=n(positive)./d(positive);
r(d==0 & n==0)=1;
med=finite_median(r);
end

function med=finite_median(x)
x=x(isfinite(x));
if isempty(x), med=NaN; else, med=median(x); end
end
