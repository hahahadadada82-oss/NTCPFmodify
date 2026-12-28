function report = rr2_paired_summary(outdir,dataset_ids,starts,methods)
%RR2_PAIRED_SUMMARY Table-III equal-sweep evidence from saved original runs.
% report=rr2_paired_summary(class_dir,1,1:20); % all eight saved variants
% Original runtimes/reference overhead are retained. Offline replay is never
% used as an efficiency measurement. Failed checks remain in the denominator.
root=r4_setup();
M=load(fullfile(outdir,'manifest.mat'),'cfg','source_signature'); cfg=M.cfg;
cfg=rr2_resolve_methods(cfg);
if ~cfg.halpern_safeguard
    error('RR2:PairedSummaryNotApplicable', ...
        ['This batch accepts Halpern steps directly (halpern_safeguard=false). ', ...
        'A safeguard-window Table III is not applicable; no reference windows or zero-check summary will be fabricated.']);
end
assert(isfield(M,'source_signature') && ...
    strcmp(M.source_signature,r4_source_signature(root)), ...
    'Core source differs from the saved run; restore that version before replay.');
if nargin<2 || isempty(dataset_ids), dataset_ids=1; end
if nargin<3 || isempty(starts), starts=1:cfg.starts; end
if nargin<4 || isempty(methods)
    methods=cfg.methods([cfg.method_specs.is_halpern]);
end
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
assert(~isempty(methods) && all(ismember(methods,cfg.methods)), ...
    'Select saved Halpern family/history IDs from the manifest.');
for k=1:numel(methods)
    selected_spec=r4_method_spec(methods{k},cfg.history);
    assert(selected_spec.is_halpern,'Table III applies to the saved Halpern variants.');
end
assert(numel(unique(methods))==numel(methods),'Methods must not be repeated.');
assert(~isempty(dataset_ids) && all(ismember(dataset_ids,1:cfg.datasets)) && ...
    numel(unique(dataset_ids))==numel(dataset_ids),'Invalid dataset IDs.');
assert(~isempty(starts) && all(ismember(starts,1:cfg.starts)) && ...
    numel(unique(starts))==numel(starts),'Invalid initialization IDs.');
dest=fullfile(outdir,'paired_summary'); diagdir=fullfile(dest,'diagnostics');
if ~exist(diagdir,'dir'), mkdir(diagdir); end
trial_rows=repmat(trial_template(),0,1);
event_rows=repmat(event_template(),0,1);
for c=1:numel(cfg.cases)
    class_id=cfg.cases(c).id;
    for d=reshape(dataset_ids,1,[])
        input=fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',class_id,d));
        assert(exist(input,'file')==2, ...
            'Missing saved synthetic instance: %s. This helper requires instances/*.mat.',input);
        data=load(input,'Y');
        for j=reshape(starts,1,[])
            for m=1:numel(methods)
                method=methods{m}; id=sprintf('c%02d_d%03d_i%03d',class_id,d,j);
                method_file=regexprep(method,'[^a-zA-Z0-9]','_');
                filename=fullfile(outdir,'runs',[id,'_',method_file,'.mat']);
                assert(exist(filename,'file')==2,'Missing paired original run: %s.',filename);
                saved=load(filename,'result'); r=saved.result; original=r.details;
                [method_spec,method_source]=rr2_result_method(r,cfg);
                assert(strcmp(method_spec.id,method),'Run filename and saved method disagree.');
                required={'checkpoint_iters','checkpoint_f','candidate_f', ...
                    'reference_f','checkpoint_before_f','checkpoint_interval_sweeps', ...
                    'check_record','num_checks','num_rollbacks','reference_failures', ...
                    'failed_check','reference_time'};
                assert(all(isfield(original,required)) && isfield(r.trace,'iter'), ...
                    'Original run lacks required checkpoint/counter fields: %s.',filename);
                checkpoints=original.checkpoint_iters(:);
                ncomplete=numel(checkpoints); nfail=original.reference_failures;
                assert(all([original.num_checks,nfail,original.num_rollbacks]>=0) && ...
                    all(mod([original.num_checks,nfail,original.num_rollbacks],1)==0), ...
                    'Invalid original event counters.');
                last_iter=r.trace.iter(end);
                expected_last=0;
                if ncomplete>0, expected_last=checkpoints(end); end
                counters_ok=original.num_checks==ncomplete+nfail && ...
                    original.num_rollbacks==sum(original.check_record) && ...
                    numel(original.check_record)==ncomplete;
                prefix_ok=isscalar(last_iter) && isfinite(last_iter) && ...
                    last_iter==expected_last && last_iter>=0 && mod(last_iter,1)==0 && ...
                    all(diff([0;checkpoints])>0);
                D=struct('table',table(),'core',struct(),'timing_comparable',false);
                aligned=false; replay_status='invalid_original_metadata';
                message='Original counters or accepted prefix are inconsistent.';
                if counters_ok && prefix_ok && last_iter==0
                    aligned=true; replay_status='empty_accepted_prefix'; message='';
                elseif counters_ok && prefix_ok
                    diagcfg=cfg; diagcfg.max_iters=last_iter; diagcfg.max_time=Inf;
                    diagcfg.history=method_spec.history;
                    try
                        D=r4_paired_ablation(data.Y,r.U0,diagcfg,method_spec.id);
                        fields={'checkpoint_iters','check_record','checkpoint_f', ...
                            'candidate_f','reference_f','checkpoint_before_f', ...
                            'checkpoint_interval_sweeps'};
                        matches=true;
                        for k=1:numel(fields)
                            field=fields{k};
                            matches=matches && isfield(D.core,field) && ...
                                same_values(original.(field),D.core.(field));
                        end
                        aligned=matches && height(D.table)==ncomplete;
                        if aligned
                            replay_status='aligned'; message='';
                        else
                            replay_status='replay_mismatch';
                            message='Replayed checkpoint sequence, decision, or objective differs.';
                        end
                    catch exception
                        replay_status='replay_error';
                        message=[exception.identifier,': ',exception.message];
                    end
                end
                if ~aligned
                    warning('RR2:PairedReplay','%s %s: %s',id,method,message);
                end
                first_event=numel(event_rows)+1;
                for k=1:ncomplete
                    e=event_template();
                    e.problem=id; e.class_id=class_id; e.dataset=d;
                    e.start=j; e.method=method; e.event_index=k;
                    e.method_family=method_spec.family; e.method_history=method_spec.history;
                    e.method_canonical_id=method_spec.canonical_id;
                    e.iteration=checkpoints(k); e.kind='completed_check';
                    e.sweeps=original.checkpoint_interval_sweeps(k);
                    e.rolled_back=original.check_record(k);
                    e.F_start=original.checkpoint_before_f(k);
                    e.F_candidate=original.candidate_f(k);
                    e.F_reference=original.reference_f(k);
                    e.F_accepted=original.checkpoint_f(k);
                    e.replay_aligned=aligned; e.status=replay_status;
                    if aligned
                        e.F_q_base=D.table.F_q_base(k);
                        e.extra_decrease=e.F_q_base-e.F_candidate;
                        e.finite_gain=all(isfinite([e.F_q_base,e.F_candidate,e.extra_decrease]));
                        if e.finite_gain
                            e.positive_threshold=100*eps*max([1,abs(e.F_q_base),abs(e.F_candidate)]);
                            e.positive=e.extra_decrease>e.positive_threshold;
                            e.status='finite_pair';
                        else
                            e.status='nonfinite_pair';
                        end
                    end
                    event_rows(end+1,1)=e; %#ok<AGROW>
                end
                for k=1:nfail
                    e=event_template();
                    e.problem=id; e.class_id=class_id; e.dataset=d;
                    e.start=j; e.method=method; e.event_index=ncomplete+k;
                    e.method_family=method_spec.family; e.method_history=method_spec.history;
                    e.method_canonical_id=method_spec.canonical_id;
                    e.kind='reference_failure'; e.status='reference_failure';
                    % The core currently stops after its first failed check.
                    if k==1 && ~isempty(fieldnames(original.failed_check))
                        f=original.failed_check;
                        e.iteration=f.iteration; e.sweeps=f.interval_sweeps;
                        e.F_start=f.checkpoint_before;
                        e.F_candidate=f.candidate_f; e.F_reference=f.reference_f;
                    end
                    event_rows(end+1,1)=e; %#ok<AGROW>
                end
                for k=1:max(0,original.num_checks-ncomplete-nfail)
                    e=event_template();
                    e.problem=id; e.class_id=class_id; e.dataset=d;
                    e.start=j; e.method=method; e.event_index=ncomplete+nfail+k;
                    e.method_family=method_spec.family; e.method_history=method_spec.history;
                    e.method_canonical_id=method_spec.canonical_id;
                    e.kind='unaccounted_check'; e.status='invalid_original_metadata';
                    event_rows(end+1,1)=e; %#ok<AGROW>
                end
                subset=event_rows(first_event:end);
                finite=[subset.finite_gain]; gains=[subset(finite).extra_decrease];
                stats=quartiles(gains);
                t=trial_template();
                t.problem=id; t.class_id=class_id; t.dataset=d;
                t.start=j; t.method=method; t.original_status=r.status;
                t.method_family=method_spec.family; t.method_history=method_spec.history;
                t.method_canonical_id=method_spec.canonical_id;
                t.method_metadata_source=method_source;
                t.checks=original.num_checks; t.completed_checks=ncomplete;
                t.rollbacks=original.num_rollbacks; t.reference_failures=nfail;
                t.replay_aligned=aligned; t.replay_status=replay_status;
                t.replay_message=message; t.accepted_last_iter=last_iter;
                t.finite_pairs=sum(finite);
                t.nonfinite_pairs=sum(strcmp({subset.status},'nonfinite_pair'));
                t.unverified_completed_checks=ncomplete-double(aligned)*ncomplete;
                t.unaccounted_checks=original.num_checks-ncomplete-nfail;
                t.gain_q1=stats(1); t.gain_median=stats(2); t.gain_q3=stats(3);
                t.gain_iqr=stats(3)-stats(1);
                t.positive_count=sum([subset.positive]);
                t.positive_denominator=original.num_checks;
                t.positive_proportion=ratio(t.positive_count,t.positive_denominator);
                t.reference_seconds=original.reference_time;
                t.runtime_seconds=r.runtime;
                t.reference_fraction=ratio(t.reference_seconds,t.runtime_seconds);
                trial_rows(end+1,1)=t; %#ok<AGROW>
                D.replay_aligned=aligned; D.replay_status=replay_status;
                D.replay_message=message; D.accepted_prefix_iter=last_iter;
                D.original_result_file=filename; D.original_source_signature=M.source_signature;
                D.original_trial_summary=t;
                D.method_spec=method_spec;
                D.definition='F(q unaccelerated sweeps from Z)-F(actual anchored candidate from Z)';
                if isfield(D,'core')
                    large=intersect(fieldnames(D.core),{'Ustore','Vstore','Wstore'});
                    if ~isempty(large), D.core=rmfield(D.core,large); end
                end
                target=fullfile(diagdir,[id,'_',method_file,'.mat']);
                temporary=[target,'.partial.mat'];
                save(temporary,'D','-v7.3'); movefile(temporary,target,'f');
            end
        end
    end
end
per_trial=struct2table(trial_rows,'AsArray',true);
if isempty(event_rows)
    events=struct2table(event_template(),'AsArray',true); events(1,:)=[];
else
    events=struct2table(event_rows,'AsArray',true);
end
summary_rows=struct([]);
for c=reshape(unique(per_trial.class_id),1,[])
    for m=1:numel(methods)
        take=per_trial.class_id==c & strcmp(per_trial.method,methods{m});
        t=per_trial(take,:);
        ev=events(events.class_id==c & strcmp(events.method,methods{m}),:);
        values=ev.extra_decrease(ev.finite_gain); stats=quartiles(values);
        s.class_id=c; s.method=methods{m}; s.trials=height(t);
        method_spec=r4_method_spec(methods{m},cfg.history);
        s.method_family=method_spec.family; s.method_history=method_spec.history;
        s.method_canonical_id=method_spec.canonical_id;
        s.original_checks=sum(t.checks); s.completed_checks=sum(t.completed_checks);
        s.rollbacks=sum(t.rollbacks); s.reference_failures=sum(t.reference_failures);
        s.finite_pairs=sum(t.finite_pairs); s.nonfinite_pairs=sum(t.nonfinite_pairs);
        s.unverified_completed_checks=sum(t.unverified_completed_checks);
        s.unaccounted_checks=sum(t.unaccounted_checks);
        s.unaligned_trials=sum(~t.replay_aligned);
        s.empty_prefix_trials=sum(strcmp(t.replay_status,'empty_accepted_prefix'));
        s.gain_q1=stats(1); s.gain_median=stats(2); s.gain_q3=stats(3);
        s.gain_iqr=stats(3)-stats(1);
        s.positive_count=sum(t.positive_count);
        s.positive_denominator=sum(t.positive_denominator);
        s.positive_proportion=ratio(s.positive_count,s.positive_denominator);
        s.reference_seconds_total=sum(t.reference_seconds);
        s.runtime_seconds_total=sum(t.runtime_seconds);
        s.reference_fraction_total=ratio(s.reference_seconds_total,s.runtime_seconds_total);
        cq=quartiles(t.checks); rq=quartiles(t.rollbacks);
        s.checks_q1=cq(1); s.checks_median=cq(2); s.checks_q3=cq(3);
        s.rollbacks_q1=rq(1); s.rollbacks_median=rq(2); s.rollbacks_q3=rq(3);
        rt=quartiles(t.runtime_seconds); rf=quartiles(t.reference_fraction);
        s.runtime_q1=rt(1); s.runtime_median=rt(2); s.runtime_q3=rt(3);
        s.reference_fraction_q1=rf(1); s.reference_fraction_median=rf(2);
        s.reference_fraction_q3=rf(3);
        summary_rows(end+1)=s; %#ok<AGROW>
    end
end
summary=struct2table(summary_rows,'AsArray',true);
writetable(per_trial,fullfile(dest,'paired_per_trial.csv'));
writetable(events,fullfile(dest,'paired_events.csv'));
writetable(summary,fullfile(dest,'paired_summary.csv'));
policy=struct('definition','equal number of outer sweeps, not equal time or inner work', ...
    'positive_threshold','100*eps*max(1,abs(F_q_base),abs(F_candidate))', ...
    'positive_denominator','all ORIGINAL checks, including reference failures and nonfinite/unverified pairs', ...
    'timing','original saved solver runtime/reference time only; offline replay excluded', ...
    'quartiles','linear interpolation at 1+(n-1)*p over finite verified gains', ...
    'dataset_ids',dataset_ids,'starts',starts,'methods',{methods});
save(fullfile(dest,'paired_summary.mat'),'per_trial','events','summary','policy','cfg');
report=struct('per_trial',per_trial,'events',events,'summary',summary, ...
    'policy',policy,'output_directory',dest);
end

function e=event_template()
e=struct('problem','','class_id',NaN,'dataset',NaN,'start',NaN,'method','', ...
    'method_family','','method_history','','method_canonical_id','', ...
    'event_index',NaN,'iteration',NaN,'kind','','sweeps',NaN,'rolled_back',NaN, ...
    'F_start',NaN,'F_q_base',NaN,'F_candidate',NaN,'F_reference',NaN, ...
    'F_accepted',NaN,'extra_decrease',NaN,'positive_threshold',NaN, ...
    'replay_aligned',false,'finite_gain',false,'positive',false,'status','');
end

function t=trial_template()
t=struct('problem','','class_id',NaN,'dataset',NaN,'start',NaN,'method','', ...
    'method_family','','method_history','','method_canonical_id','','method_metadata_source','', ...
    'original_status','','checks',0,'completed_checks',0,'rollbacks',0, ...
    'reference_failures',0,'replay_aligned',false,'replay_status','', ...
    'replay_message','','accepted_last_iter',0,'finite_pairs',0, ...
    'nonfinite_pairs',0,'unverified_completed_checks',0,'unaccounted_checks',0, ...
    'gain_q1',NaN,'gain_median',NaN,'gain_q3',NaN,'gain_iqr',NaN, ...
    'positive_count',0,'positive_denominator',0,'positive_proportion',NaN, ...
    'reference_seconds',NaN,'runtime_seconds',NaN,'reference_fraction',NaN);
end

function answer=same_values(a,b)
a=a(:); b=b(:);
answer=numel(a)==numel(b);
if ~answer, return; end
if isempty(a), return; end
finite=isfinite(a) & isfinite(b);
special=~finite;
answer=isequaln(a(special),b(special));
if answer && any(finite)
    bound=128*eps*max([ones(sum(finite),1),abs(a(finite)),abs(b(finite))],[],2);
    answer=all(abs(a(finite)-b(finite))<=bound);
end
end

function values=quartiles(x)
x=sort(x(isfinite(x))); x=x(:);
values=NaN(1,3);
if isempty(x), return; end
p=[0.25,0.5,0.75];
for k=1:3
    location=1+(numel(x)-1)*p(k); lo=floor(location); hi=ceil(location);
    values(k)=x(lo)+(location-lo)*(x(hi)-x(lo));
end
end

function value=ratio(a,b)
value=NaN;
if isfinite(a) && isfinite(b) && b>0, value=a/b; end
end
