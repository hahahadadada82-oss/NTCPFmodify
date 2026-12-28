function report = r4u_plot_guarded_paired(old_dir,new_dir,outdir,opts)
%R4U_PLOT_GUARDED_PAIRED Offline comparison of paired safeguard experiments.
% report = r4u_plot_guarded_paired(old_dir,new_dir,outdir,opts)
% OLD_DIR: original unchecked batch with AHALS/HER/GN/L-BFGS-B and Halpern runs.
% NEW_DIR: guarded Halpern rerun (same saved tensors AND initial factors).
% No solver is called; all four controls are read from OLD_DIR only.
% opts.methods           = {} (all guarded AHALS-H variants in NEW_DIR)
% opts.include_unguarded = false (also export matched on/off profile panels)
% opts.fit_tolerance     = 1e-6 (relative reconstruction residual, clean only)
% opts.allow_partial     = false (require every expected paired start)
%
% Plot denominators include every complete paired start, including all-failed
% starts. A failure never masquerades as a timeout or as a success. Targets
% use only actual online accepted points within the original wall-clock
% budget. Endpoint quality uses the actual LAST such point, even after a
% KKT miss. The raw objective is f_data=||Y-X||_F^2/2 (no ridge term).
%
% Input array equality is checked, including U0 inside EVERY loaded run.
% Different code revisions/environments are recorded and warned about
% (not used as a hard equality gate for descriptive historical comparisons).

if nargin<4 || isempty(opts), opts=struct; end
if nargin<3 || isempty(outdir), outdir=fullfile(new_dir,'paired_comparison'); end
assert(isstruct(opts)&&isscalar(opts),'opts must be a scalar structure.');
defaults=struct('methods',{{}},'include_unguarded',false, ...
    'fit_tolerance',1e-6,'allow_partial',false);
for nm=fieldnames(opts).'
    assert(isfield(defaults,nm{1}),'Unknown comparison option: %s.',nm{1});
end
for nm=fieldnames(defaults).'
    if ~isfield(opts,nm{1}), opts.(nm{1})=defaults.(nm{1}); end
end
validateattributes(opts.fit_tolerance,{'numeric'}, ...
    {'real','finite','scalar','positive'},mfilename,'fit_tolerance');
assert(islogical(opts.include_unguarded)&&isscalar(opts.include_unguarded), ...
    'include_unguarded must be true or false.');
assert(islogical(opts.allow_partial)&&isscalar(opts.allow_partial), ...
    'allow_partial must be true or false.');
old_dir=canonical(old_dir); new_dir=canonical(new_dir); outdir=canonical(outdir);
assert(~samepath(old_dir,new_dir),'Original and guarded directories must differ.');
for base={old_dir,new_dir}
    for sub={'','runs','instances','initials'}
        assert(~samepath(outdir,canonical(fullfile(base{1},sub{1}))), ...
            'Specify a separate analysis directory; never write into a solver root or its run records.');
    end
end
% Path setup only, never dependency preparation or solver execution.
if exist('r4a_load_instance','file')~=2
    repo=fileparts(mfilename('fullpath'));
    addpath(fullfile(repo,'allatonce'),fullfile(repo,'revision'));
    if exist('r4a_setup','file')==2, r4a_setup(); end
end
assert(exist('r4a_load_instance','file')==2, ...
    'Add the current NTCPF repository paths first (r4a_setup).');
old=load(fullfile(old_dir,'manifest.mat')); new=load(fullfile(new_dir,'manifest.mat'));
assert(isfield(old,'cfg')&&isfield(new,'cfg'),'Both directories must contain experiment manifests.');
c=old.cfg; n=new.cfg;
recorded_source=field_or(new,'source',struct());
if isfield(recorded_source,'manifest_sha256')
    assert(strcmp(rr2_file_sha256(fullfile(old_dir,'manifest.mat')),recorded_source.manifest_sha256), ...
        'The original manifest changed after the guarded experiment was created.');
end
hash_check=isfield(recorded_source,'compared_methods')&&isfield(recorded_source,'compared_run_sha256');
assert(isfield(c,'halpern_safeguard')&&~c.halpern_safeguard&& ...
    isfield(n,'halpern_safeguard')&&n.halpern_safeguard, ...
    'First directory must be unchecked; second directory must be guarded.');
assert(isscalar(c.cases)&&isscalar(n.cases)&&isequaln(c.cases,n.cases), ...
    'Data case (size, rank, noise, collinearity) differs.');
required={'xi','normalize_data','seed','datasets','starts','max_time','max_iters', ...
    'kkt_target','stop_tolerance','stopping_rule','inner_iters','inner_tolerance'};
for k=1:numel(required)
    key=required{k};
    assert(isfield(c,key)&&isfield(n,key)&&isequaln(c.(key),n.(key)), ...
        'Original and guarded settings differ or lack %s.',key);
end
optional={'trace_objective','store_trace_factors','gtol','ftol','xtol', ...
    'lbfgs_memory','max_total_iters','cg_max_iters','cg_tol','gn_delta'};
for k=1:numel(optional)
    key=optional{k};
    if isfield(c,key)&&isfield(n,key)
        assert(isequaln(c.(key),n.(key)),'Solver setting differs: %s.',key);
    end
end
assert(isfinite(c.max_time)&&c.max_time>0&&c.kkt_target>0&& ...
    c.stop_tolerance==c.kkt_target,'A common finite time budget and positive online KKT threshold are required.');
assert(isfield(n,'check_interval')&&isfield(n,'safeguard_decrease_fraction'), ...
    'Guarded manifest must record q and theta.');
assert(n.check_interval>=1 && n.check_interval==fix(n.check_interval) && ...
    n.safeguard_decrease_fraction>0 && n.safeguard_decrease_fraction<=1, ...
    'Invalid guarded q/theta.');
old_methods=textcells(c.methods); new_methods=textcells(n.methods);
controls={'AHALS','HER','GN','L-BFGS-B'};
assert(all(ismember(controls,old_methods)),'The original directory must contain all four saved control methods.');
methods=textcells(opts.methods);
if isempty(methods)
    is_h=startsWith(new_methods,'AHALS-H');
    methods=new_methods(is_h);
end
assert(~isempty(methods)&&numel(unique(methods))==numel(methods)&& ...
    all(startsWith(methods,'AHALS-H'))&&all(ismember(methods,old_methods))&& ...
    all(ismember(methods,new_methods)), ...
    'Select distinct, common AHALS-H methods from both manifests.');
clean=all(c.cases.noise_levels==0);
provenance=struct('old_dir',old_dir,'new_dir',new_dir, ...
    'old_source_signature',field_or(old,'source_signature',''), ...
    'new_source_signature',field_or(new,'source_signature',''), ...
    'old_environment',field_or(old,'environment',struct()), ...
    'new_environment',field_or(new,'environment',struct()), ...
    'old_engine_signature',field_or(old,'engine_signature',struct()), ...
    'new_engine_signature',field_or(new,'engine_signature',struct()));
provenance.same_source_signature=~isempty(provenance.old_source_signature)&& ...
    isequaln(provenance.old_source_signature,provenance.new_source_signature);
provenance.same_recorded_matlab_platform=false;
oe=provenance.old_environment; ne=provenance.new_environment;
if all(isfield(oe,{'matlab','computer'}))&&all(isfield(ne,{'matlab','computer'}))
    provenance.same_recorded_matlab_platform=isequaln(oe.matlab,ne.matlab)&&isequaln(oe.computer,ne.computer);
end
if ~provenance.same_source_signature
    warning('R4U:HistoricalSource', ...
        'Source signatures differ/are missing. Timings are historical comparisons, not isolated safeguard effects.');
end
if ~provenance.same_recorded_matlab_platform
    warning('R4U:HistoricalEnvironment', ...
        'Recorded MATLAB version/platform differs or is unavailable. Interpret timing comparisons cautiously.');
end
% The old baseline curves are historical saved timings, not measurements on
% this machine today. Hardware/system load may still differ even if MATLAB
% versions match. This is stated in provenance.txt and report.policy.

% Inventory the paired data before doing any profiling.
np=c.datasets*c.starts;
ids=cell(np,1); dd=zeros(np,1); ss=zeros(np,1);
all_names=[controls,methods,methods];
all_labels=[controls,strcat(methods,' [ON]'),strcat(methods,' [OFF]')];
is_on=[false(1,4),true(1,numel(methods)),false(1,numel(methods))];
nm=numel(all_names);
present=false(np,nm);
for d=1:c.datasets
    for j=1:c.starts
        p=(d-1)*c.starts+j;
        ids{p}=sprintf('c%02d_d%03d_i%03d',c.cases.id,d,j);
        dd(p)=d; ss(p)=j;
        for k=1:nm
            folder=old_dir; if is_on(k), folder=new_dir; end
            present(p,k)=isfile(runfile(folder,ids{p},all_names{k}));
        end
    end
end
complete=all(present,2);
missing=find(~complete);
coverage=table(string(ids),dd,ss,complete,sum(present,2), ...
    repmat(nm,np,1),'VariableNames',{'problem','dataset','start','complete','found_runs','expected_runs'});
if ~isempty(missing) && ~opts.allow_partial
    p=missing(1); k=find(~present(p,:),1);
    folder=old_dir; if is_on(k), folder=new_dir; end
    error('R4U:IncompletePair', ...
        '%d/%d starts are complete. Missing %s. Finish the rerun first (or explicitly set allow_partial=true).', ...
        nnz(complete),np,runfile(folder,ids{p},all_names{k}));
end
assert(any(complete),'No complete paired start has all requested methods.');
if nnz(complete)<np
    warning('R4U:PreliminaryPaired','Preliminary plots use %d/%d COMPLETE pairs, excluding missing runs (not solver failures).',nnz(complete),np);
end
keep=find(complete); pcount=numel(keep);
fprintf('Checking %d complete paired starts (%d expected), %d saved methods per start.\n',pcount,np,nm);
rows=repmat(row_template(),pcount*nm,1);
kkt_times=Inf(pcount,nm); joint_times=Inf(pcount,nm);
endpoint_f=NaN(pcount,nm); endpoint_kkt=NaN(pcount,nm); endpoint_rel=NaN(pcount,nm);
Ynorm=NaN; last_d=-1;
for i=1:pcount
    p=keep(i); d=dd(p); j=ss(p); id=ids{p};
    if last_d~=d
        inst=sprintf('c%02d_d%03d.mat',c.cases.id,d);
        left=r4a_load_instance(fullfile(old_dir,'instances',inst));
        right=r4a_load_instance(fullfile(new_dir,'instances',inst));
        assert(isequaln(left.Y,right.Y)&&isequaln(left.Utrue,right.Utrue), ...
            'Actual tensor or ground truth differs in dataset %d.',d);
        assert(isnumeric(left.Y)&&isreal(left.Y)&&all(isfinite(left.Y(:)))&& ...
            isequal(size(left.Y),c.cases.dims), 'Invalid original tensor %d.',d);
        Ynorm=norm(left.Y(:)); assert(isfinite(Ynorm)&&Ynorm>0,'Invalid data norm.');
        last_d=d; clear left right;
    end
    shared=read_initial(old_dir,id);
    assert(isequaln(shared,read_initial(new_dir,id)), ...
        'Saved initial factors differ for %s.',id);
    f0=NaN(1,nm);
    for k=1:nm
        folder=old_dir; cfg=c; if is_on(k), folder=new_dir; cfg=n; end
        path=runfile(folder,id,all_names{k});
        if ~is_on(k)&&hash_check
            ix=find(strcmp(recorded_source.compared_methods,all_names{k}),1);
            assert(~isempty(ix)&&strcmp(rr2_file_sha256(path),recorded_source.compared_run_sha256{d,j,ix}), ...
                'An original saved run changed after the guarded experiment was created: %s.',path);
        end
        L=load(path,'result');
        assert(isfield(L,'result'),'Missing result struct.');
        r=L.result;
        assert(all(isfield(r,{'method','problem_id','dataset','start','class_id','xi','U0','normY2','trace','stopping','status','runtime'})), ...
            'Incomplete solver record: %s / %s.',id,all_names{k});
        assert(strcmp(r.method,all_names{k})&&strcmp(r.problem_id,id)&& ...
            r.dataset==d&&r.start==j&&r.class_id==c.cases.id&&r.xi==c.xi, ...
            'Saved method/paired identity differs: %s / %s.',id,all_names{k});
        assert(isequaln(r.U0,shared),'A run did not use the common U0: %s / %s.',id,all_names{k});
        assert(abs(r.normY2-Ynorm^2)<=1e-9*max(1,Ynorm^2),'Saved observation norm differs: %s / %s.',id,all_names{k});
        assert(strcmp(r.stopping.rule,c.stopping_rule)&&r.stopping.tolerance==c.stop_tolerance, ...
            'Saved stopping protocol differs: %s / %s.',id,all_names{k});
        actual_guard=isfield(r,'halpern_safeguard')&&logical(r.halpern_safeguard);
        assert(actual_guard==is_on(k),'Saved safeguard setting differs: %s / %s.',id,all_names{k});
        if is_on(k)
            assert(isfield(r,'details')&&isfield(r.details,'check_interval')&& ...
                r.details.check_interval==n.check_interval&& ...
                isfield(r,'safeguard_decrease_fraction')&&r.safeguard_decrease_fraction==n.safeguard_decrease_fraction, ...
                'Saved guarded q/theta differs: %s / %s.',id,all_names{k});
            assert(strcmp(r.acceptance_mode,'periodic_window')&&strcmp(r.window_reference,'exact_column_scan'), ...
                'Unexpected guarded AHALS reference protocol.');
        end
        t=r.trace;
        assert(all(isfield(t,{'t','fit','kkt_rel','is_accepted','iter'})), ...
            'Online actual-iterate histories are required.');
        sec=t.t(:); f=t.fit(:); eta=t.kkt_rel(:); iter=t.iter(:); acc=t.is_accepted(:);
        assert(~isempty(sec)&&numel(sec)==numel(f)&&numel(sec)==numel(eta)&& ...
            numel(sec)==numel(iter)&&numel(sec)==numel(acc)&&all(acc==0|acc==1), ...
            'Malformed scalar trace.');
        valid=logical(acc)&isfinite(sec)&sec>=0&sec<=c.max_time;
        rel=NaN(size(f)); ok=isfinite(f)&f>=0; rel(ok)=sqrt(f(ok))*sqrt(2)/Ynorm;
        kkt_ok=valid&isfinite(eta)&eta>=0&eta<=c.kkt_target;
        hit=find(kkt_ok,1); jhit=[];
        if clean, jhit=find(kkt_ok&isfinite(rel)&rel<=opts.fit_tolerance,1); end
        tail=find(valid,1,'last'); f0(k)=f(1);
        y=row_template();
        y.problem=string(id); y.dataset=d; y.start=j; y.method=string(all_names{k});
        y.label=string(all_labels{k}); y.guard_on=is_on(k); y.status=string(r.status);
        y.runtime=r.runtime; y.budget_overrun=max(0,r.runtime-c.max_time);
        if ~isempty(hit), y.time_to_kkt=sec(hit); y.iterations_to_kkt=iter(hit); end
        y.kkt_success=isfinite(y.time_to_kkt);
        if ~isempty(jhit), y.time_to_joint_target=sec(jhit); end
        y.joint_success=clean&&isfinite(y.time_to_joint_target);
        if ~clean, y.time_to_joint_target=NaN; end
        if ~isempty(tail)
            y.last_in_budget_time=sec(tail); y.last_in_budget_iteration=iter(tail);
            if ok(tail), y.f_data_last_in_budget=f(tail); y.relative_fit_last_in_budget=rel(tail); end
            if isfinite(eta(tail))&&eta(tail)>=0, y.kkt_last_in_budget=eta(tail); end
            y.last_in_budget_point_exists=true;
        end
        % No terminal validation done after the time budget is substituted.
        y.endpoint_objective_available=isfinite(y.f_data_last_in_budget);
        y.best_observed_in_budget_fit=min([Inf;f(valid&ok)]);
        if ~isfinite(y.best_observed_in_budget_fit), y.best_observed_in_budget_fit=NaN; end
        if is_on(k)&&exist('r4a_safeguard_row','file')==2
            g=r4a_safeguard_row(r,c.max_time,c.kkt_target);
            y.guard_counter_valid=g.counter_valid; y.guard_checks_attempted=g.attempted_checks;
            y.guard_checks_completed=g.completed_checks; y.guard_rejections=g.rejected_checks;
            y.guard_rejection_fraction=g.rejection_fraction;
        end
        rows((i-1)*nm+k)=y;
        kkt_times(i,k)=y.time_to_kkt; joint_times(i,k)=y.time_to_joint_target;
        endpoint_f(i,k)=y.f_data_last_in_budget; endpoint_kkt(i,k)=y.kkt_last_in_budget;
        endpoint_rel(i,k)=y.relative_fit_last_in_budget;
        clear L r t;
    end
    assert(all(isfinite(f0))&&max(f0)-min(f0)<=1e-9*max(1,abs(f0(1))), ...
        'Recorded initial objective differs across paired methods at %s.',id);
    if mod(i,5)==0||i==pcount, fprintf('  Verified and read %d/%d starts.\n',i,pcount); end
end
by_run=struct2table(rows); ids=ids(keep);
coverage_matrix=present;
summary=method_summary(all_labels,kkt_times,joint_times,endpoint_f,endpoint_rel,clean);
[paired,ablation]=paired_summary(by_run,methods,pcount,clean);
provenance.actual_tensors_and_ground_truth_equal=true;
provenance.actual_initials_equal_in_every_loaded_run=true;
provenance.original_saved_run_hashes_verified=hash_check;
provenance.expected_pairs=np;
provenance.complete_pairs=pcount;
policy=struct( ...
    'time',['First online actual accepted point reaching the requested common tolerance ', ...
            'inside the budget. Inf denotes failure on completed solver runs.'], ...
    'quality',['Last actual accepted point inside budget, excluding nonfinite/negative objective ', ...
               'values but keeping KKT misses. Never use post-budget terminal validation.'], ...
    'profile',['Denominator is the fastest displayed method for each paired start. ', ...
               'All-failed complete starts remain in the denominator; curves stop at tau=100.'], ...
    'comparison',['Old controls and unchecked trajectory timings are historical stored values; ', ...
                  'source signature/environment are recorded, not proof of identical hardware/load.'], ...
    'paired_ratio','t_on/t_off only if both hit the KKT target; positive >1 means on is slower.', ...
    'joint','For clean tensors only: actual online point must satisfy both KKT and relative residual targets.');
if ~isfolder(outdir), mkdir(outdir); end
writetable(coverage,fullfile(outdir,'coverage.csv'));
writetable(by_run,fullfile(outdir,'guarded_paired_by_run.csv'));
writetable(summary,fullfile(outdir,'method_summary.csv'));
writetable(paired,fullfile(outdir,'on_off_paired_by_run.csv'));
writetable(ablation,fullfile(outdir,'on_off_summary.csv'));
write_provenance(outdir,provenance,policy,c,n,opts,clean);
heading=sprintf('%dx%dx%d, R=%d, c=%.4g; safeguard q=%d, theta=%.4g; %d/%d pairs', ...
    c.cases.dims,c.cases.rank,c.cases.collinearity,n.check_interval,n.safeguard_decrease_fraction,pcount,np);
ng=numel(methods); main=1:(4+ng);
profiles=struct();
profiles.kkt=export_profile(outdir,'guarded_vs_baselines_kkt_profile',ids,all_labels(main), ...
    kkt_times(:,main),heading,sprintf('Fraction reaching KKT <= %.0e',c.kkt_target));
make_distribution(outdir,'guarded_vs_baselines_objective_distribution',all_labels(main), ...
    endpoint_f(:,main),isfinite(kkt_times(:,main)),heading);
if clean
    profiles.joint=export_profile(outdir,'guarded_vs_baselines_joint_profile',ids,all_labels(main), ...
        joint_times(:,main),heading,sprintf('Fraction reaching KKT <= %.0e AND relative fit <= %.0e', ...
        c.kkt_target,opts.fit_tolerance));
end
if opts.include_unguarded
    % No unreadable 42-curve plot. Use equal-sized chunks; each includes
    % the original four baselines plus matched ON and OFF variants.
    chunks=cell(ceil(ng/8),1);
    for group=1:numel(chunks)
        a=(group-1)*8+1:min(group*8,ng);
        cols=[1:4,4+a,4+ng+a];
        key=sprintf('matched_on_off_part%02d',group);
        chunks{group}=export_profile(outdir,[key '_kkt_profile'],ids,all_labels(cols), ...
            kkt_times(:,cols),heading,sprintf('Fraction reaching KKT <= %.0e',c.kkt_target));
        make_distribution(outdir,[key '_objective_distribution'],all_labels(cols), ...
            endpoint_f(:,cols),isfinite(kkt_times(:,cols)),heading);
        if clean
            export_profile(outdir,[key '_joint_profile'],ids,all_labels(cols), ...
                joint_times(:,cols),heading,sprintf('Fraction reaching KKT <= %.0e AND relative fit <= %.0e', ...
                c.kkt_target,opts.fit_tolerance));
        end
    end
    profiles.matched_on_off=chunks;
end
report=struct('ids',{ids},'methods',{all_names},'labels',{all_labels},'guard_on',is_on, ...
    'coverage',coverage,'coverage_matrix',coverage_matrix,'by_run',by_run,'summary',summary, ...
    'paired_on_off',paired,'ablation_summary',ablation,'kkt_times',kkt_times, ...
    'joint_times',joint_times,'endpoint_f',endpoint_f,'endpoint_kkt',endpoint_kkt, ...
    'endpoint_rel',endpoint_rel,'profiles',profiles,'clean_tensor',clean, ...
    'fit_tolerance',opts.fit_tolerance,'provenance',provenance,'policy',policy,'output_directory',outdir);
save(fullfile(outdir,'guarded_paired_report.mat'),'report','-v7');
fprintf('Saved paired baseline/guarded profiles and endpoint quality to:\n%s\n',outdir);
end

function row=row_template()
row=struct('problem',"",'dataset',NaN,'start',NaN,'method',"",'label',"", ...
    'guard_on',false,'status',"",'runtime',NaN,'budget_overrun',NaN, ...
    'time_to_kkt',Inf,'iterations_to_kkt',NaN,'kkt_success',false, ...
    'time_to_joint_target',Inf,'joint_success',false,'last_in_budget_time',NaN, ...
    'last_in_budget_iteration',NaN,'last_in_budget_point_exists',false, ...
    'f_data_last_in_budget',NaN,'relative_fit_last_in_budget',NaN, ...
    'kkt_last_in_budget',NaN,'endpoint_objective_available',false, ...
    'best_observed_in_budget_fit',NaN,'guard_counter_valid',false, ...
    'guard_checks_attempted',NaN,'guard_checks_completed',NaN, ...
    'guard_rejections',NaN,'guard_rejection_fraction',NaN);
end

function tab=method_summary(labels,t,j,f,rel,clean)
nm=numel(labels); count=size(t,1);
template=struct('label',"",'pairs',count,'kkt_success',0,'kkt_success_fraction',NaN, ...
    'joint_success',NaN,'objective_valid',0,'objective_zero',0,'f_q25',NaN, ...
    'f_median',NaN,'f_q75',NaN,'relative_fit_median',NaN,'median_time_among_kkt_successes',NaN);
s=repmat(template,nm,1);
for k=1:nm
    row=template; row.label=string(labels{k});
    row.kkt_success=nnz(isfinite(t(:,k))); row.kkt_success_fraction=row.kkt_success/count;
    if clean, row.joint_success=nnz(isfinite(j(:,k))); end
    row.objective_valid=nnz(isfinite(f(:,k))); row.objective_zero=nnz(f(:,k)==0);
    q=quartiles(f(:,k)); row.f_q25=q(1); row.f_median=q(2); row.f_q75=q(3);
    row.relative_fit_median=finite_median(rel(:,k));
    row.median_time_among_kkt_successes=finite_median(t(:,k)); s(k)=row;
end
tab=struct2table(s);
end

function [pairs,summary]=paired_summary(by_run,methods,pcount,clean)
p_template=struct('problem',"",'method',"",'dataset',NaN,'start',NaN, ...
    'on_kkt_success',false,'off_kkt_success',false,'both_kkt_success',false, ...
    'on_time_to_kkt',Inf,'off_time_to_kkt',Inf,'time_ratio_on_over_off',NaN, ...
    'on_f_data',NaN,'off_f_data',NaN,'f_difference_on_minus_off',NaN, ...
    'on_joint_success',NaN,'off_joint_success',NaN, ...
    'on_relative_fit',NaN,'off_relative_fit',NaN,'on_status',"",'off_status',"", ...
    'on_guard_checks_completed',NaN,'on_guard_rejections',NaN);
s_template=struct('method',"",'pairs',pcount,'on_kkt_success',0,'off_kkt_success',0, ...
    'both_kkt_success',0,'on_only_kkt_success',0,'off_only_kkt_success',0,'neither_kkt_success',0, ...
    'finite_time_ratio_pairs',0,'median_time_ratio_on_over_off',NaN, ...
    'on_f_valid',0,'off_f_valid',0,'both_f_valid',0,'on_f_strictly_lower',0, ...
    'on_f_strictly_higher',0,'on_f_equal',0,'median_on_f_data',NaN,'median_off_f_data',NaN, ...
    'median_paired_f_difference',NaN,'on_joint_success',NaN,'off_joint_success',NaN, ...
    'valid_guard_counter_runs',0,'runs_with_completed_guard_check',0, ...
    'runs_with_no_completed_guard_check',0,'completed_guard_checks',NaN, ...
    'guard_rejections',NaN,'aggregate_guard_rejection_fraction',NaN);
P=repmat(p_template,pcount*numel(methods),1); S=repmat(s_template,numel(methods),1);
for k=1:numel(methods)
    a=by_run(by_run.method==string(methods{k})&by_run.guard_on,:);
    b=by_run(by_run.method==string(methods{k})&~by_run.guard_on,:);
    assert(height(a)==pcount&&height(b)==pcount&&isequal(a.problem,b.problem),'Paired record order differs.');
    both=a.kkt_success&b.kkt_success;
    ratio=NaN(pcount,1); good=both&b.time_to_kkt>0; ratio(good)=a.time_to_kkt(good)./b.time_to_kkt(good);
    zero=both&b.time_to_kkt==0&a.time_to_kkt==0; ratio(zero)=1;
    ratio(both&b.time_to_kkt==0&a.time_to_kkt>0)=Inf;
    fa=a.f_data_last_in_budget; fb=b.f_data_last_in_budget;
    fit= isfinite(fa)&isfinite(fb);
    for i=1:pcount
        row=p_template; row.problem=a.problem(i); row.dataset=a.dataset(i); row.start=a.start(i);
        row.method=string(methods{k}); row.on_kkt_success=a.kkt_success(i); row.off_kkt_success=b.kkt_success(i);
        row.both_kkt_success=both(i); row.on_time_to_kkt=a.time_to_kkt(i); row.off_time_to_kkt=b.time_to_kkt(i);
        row.time_ratio_on_over_off=ratio(i); row.on_f_data=fa(i); row.off_f_data=fb(i);
        if fit(i), row.f_difference_on_minus_off=fa(i)-fb(i); end
        if clean, row.on_joint_success=a.joint_success(i); row.off_joint_success=b.joint_success(i); end
        row.on_relative_fit=a.relative_fit_last_in_budget(i); row.off_relative_fit=b.relative_fit_last_in_budget(i);
        row.on_status=a.status(i); row.off_status=b.status(i);
        row.on_guard_checks_completed=a.guard_checks_completed(i); row.on_guard_rejections=a.guard_rejections(i);
        P((k-1)*pcount+i)=row;
    end
    row=s_template; row.method=string(methods{k}); row.on_kkt_success=nnz(a.kkt_success); row.off_kkt_success=nnz(b.kkt_success);
    row.both_kkt_success=nnz(both); row.on_only_kkt_success=nnz(a.kkt_success&~b.kkt_success);
    row.off_only_kkt_success=nnz(~a.kkt_success&b.kkt_success); row.neither_kkt_success=nnz(~a.kkt_success&~b.kkt_success);
    row.finite_time_ratio_pairs=nnz(isfinite(ratio)); row.median_time_ratio_on_over_off=finite_median(ratio);
    row.on_f_valid=nnz(isfinite(fa)); row.off_f_valid=nnz(isfinite(fb)); row.both_f_valid=nnz(fit);
    row.on_f_strictly_lower=nnz(fit&fa<fb); row.on_f_strictly_higher=nnz(fit&fa>fb); row.on_f_equal=nnz(fit&fa==fb);
    row.median_on_f_data=finite_median(fa); row.median_off_f_data=finite_median(fb);
    row.median_paired_f_difference=finite_median(fa(fit)-fb(fit));
    if clean, row.on_joint_success=nnz(a.joint_success); row.off_joint_success=nnz(b.joint_success); end
    g=a.guard_counter_valid; row.valid_guard_counter_runs=nnz(g);
    row.runs_with_completed_guard_check=nnz(g&a.guard_checks_completed>0);
    row.runs_with_no_completed_guard_check=nnz(g&a.guard_checks_completed==0);
    if any(g)
        row.completed_guard_checks=sum(a.guard_checks_completed(g));
        row.guard_rejections=sum(a.guard_rejections(g));
        if row.completed_guard_checks>0
            row.aggregate_guard_rejection_fraction=row.guard_rejections/row.completed_guard_checks;
        end
    end
    S(k)=row;
end
pairs=struct2table(P); summary=struct2table(S);
end

function p=export_profile(outdir,key,ids,labels,times,heading,ylab)
best=min(times,[],2); ratios=Inf(size(times));
for i=1:size(times,1)
    if isfinite(best(i))&&best(i)>0, ratios(i,:)=times(i,:)/best(i);
    elseif best(i)==0, ratios(i,times(i,:)==0)=1;
    end
end
finite=ratios(isfinite(ratios)&ratios>=1&ratios<=100);
tau=unique([1;logspace(0,2,250).';finite(:);100]); rho=zeros(numel(tau),numel(labels));
for i=1:numel(tau), rho(i,:)=mean(ratios<=tau(i),1); end
success_fraction=mean(isfinite(times),1);
policy='First online actual in-budget hit; per-pair fastest DISPLAYED method; all-failed pairs retained as failures.';
methods=labels; costs=times; %#ok<NASGU>
save(fullfile(outdir,[key '.mat']),'tau','rho','ratios','ids','methods','costs','success_fraction','policy','-v7');
names=matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(labels));
T=addvars(array2table(times,'VariableNames',names),string(ids),'Before',1,'NewVariableNames','problem');
writetable(T,fullfile(outdir,[key '_times.csv']));
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 29 23]);
cl=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on');
for k=1:numel(labels)
    [col,ls,mark]=style(labels{k});
    stairs(ax,tau,rho(:,k),'Color',col,'LineStyle',ls,'LineWidth',1.7,'DisplayName',labels{k});
    ix=unique(round(linspace(1,numel(tau),7)));
    plot(ax,tau(ix),rho(ix,k),'Color',col,'Marker',mark,'LineStyle','none','MarkerSize',4,'HandleVisibility','off');
end
set(ax,'XScale','log','FontSize',10); xlim(ax,[1 100]); ylim(ax,[0 1.02]); grid(ax,'on'); box(ax,'on');
xlabel(ax,'Time ratio \tau (fastest displayed method for each pair)'); ylabel(ax,ylab,'Interpreter','none');
title(ax,{heading,'Historical saved controls; no control reruns'},'Interpreter','none','FontSize',9);
lg=legend(ax,'show','Location','southoutside','NumColumns',min(3,numel(labels)),'FontSize',8,'Interpreter','none');
lg.AutoUpdate='off';
exportgraphics(fig,fullfile(outdir,[key '.pdf']),'ContentType','vector');
p=struct('tau',tau,'rho',rho,'ratios',ratios,'costs',times,'methods',{labels},'success_fraction',success_fraction);
end

function make_distribution(outdir,key,labels,f,kkt_hit,heading)
n=numel(labels); count=size(f,1); a=f(isfinite(f)&f>0);
floorval=realmin; if ~isempty(a), floorval=max(realmin,min(a)/10); end
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 31,max(15,5+0.65*n)]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); ticks=cell(1,n);
for k=1:n
    values=f(:,k); good=isfinite(values)&values>=0; ij=find(good);
    ticks{k}=sprintf('%s  [valid %d/%d; zero %d]',labels{k},nnz(good),count,nnz(values==0));
    if isempty(ij), continue; end
    [col,~,~]=style(labels{k}); x=max(values(ij),floorval);
    offset=0.16*sin(1.9*ij); y=k+offset; hit=kkt_hit(ij,k);
    scatter(ax,x(hit),y(hit),15,col,'filled','MarkerFaceAlpha',0.5,'HandleVisibility','off');
    scatter(ax,x(~hit),y(~hit),16,col,'x','HandleVisibility','off');
    q=quartiles(values(good)); plot(ax,max(q([1 3]),floorval),[k k],'-','Color',col,'LineWidth',3);
    plot(ax,max(q(2),floorval),k,'ko','MarkerSize',5,'MarkerFaceColor','w');
end
set(ax,'XScale','log','YDir','reverse','YTick',1:n,'YTickLabel',ticks,'TickLabelInterpreter','none','FontSize',9);
ylim(ax,[0.5 n+0.5]); grid(ax,'on'); box(ax,'on');
xlabel(ax,'Raw unregularized objective f_{data} at last in-budget actual iterate');
h={heading,'Filled: KKT hit; cross: KKT miss; bar: IQR; circle: median', ...
    sprintf('Zeros shown at %.3g; invalid/unavailable values counted in CSV',floorval)};
title(ax,h,'Interpreter','none','FontSize',9);
exportgraphics(fig,fullfile(outdir,[key '.pdf']),'ContentType','vector');
end

function [col,ls,mark]=style(label)
controls={'AHALS','HER','GN','L-BFGS-B'}; b=find(strcmp(label,controls),1);
if ~isempty(b)
    palette=[.37 .37 .37;.08 .08 .08;.85 .33 .10;.00 .45 .74];
    basels={':','-.','-','-'}; markers={'o','x','^','d'};
    col=palette(b,:); ls=basels{b}; mark=markers{b}; return;
end
m=regexp(label,'AHALS-(HC|HA|HFA|HFB)-(N|E|R)-(BF|AF)','tokens','once');
assert(~isempty(m),'Unknown plot label %s.',label);
families={'HC','HA','HFA','HFB'}; mods={'N','E','R'}; histories={'BF','AF'};
a=find(strcmp(m{1},families)); z=find(strcmp(m{2},mods)); h=find(strcmp(m{3},histories));
palette=[.60 .22 .55;.94 .60 .10;.05 .62 .57;.29 .70 .10];
col=palette(a,:); if z==2, col=.68*col; elseif z==3, col=.61*col+.39; end
ls='-'; if h==2, ls='--'; end
markers={'o','^','v'}; mark=markers{z};
if contains(label,'[OFF]'), col=.55*col+.45; ls=':'; mark='x'; end
end

function write_provenance(outdir,p,policy,c,n,opts,clean)
fid=fopen(fullfile(outdir,'provenance.txt'),'w'); assert(fid>=0,'Cannot write provenance report.');
cl=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Original unchecked batch: %s\nGuarded rerun: %s\n',p.old_dir,p.new_dir);
fprintf(fid,'Source signature, original: %s\nSource signature, guarded: %s\n', ...
    char(string(p.old_source_signature)),char(string(p.new_source_signature)));
fprintf(fid,'Source match: %d\nRecorded MATLAB version/platform match: %d\n',p.same_source_signature,p.same_recorded_matlab_platform);
for field={'old_environment','new_environment'}
    env=p.(field{1}); fprintf(fid,'%s MATLAB: %s; platform: %s\n',field{1}, ...
        char(string(field_or(env,'matlab','unknown'))),char(string(field_or(env,'computer','unknown'))));
end
fprintf(fid,'Tensor and truth arrays equal: verified\nU0 equal in every loaded run: verified\n');
fprintf(fid,'Original compared run SHA256 matched recorded bank: %d\n',p.original_saved_run_hashes_verified);
fprintf(fid,'Complete pairs: %d/%d; q=%d; theta=%.17g; max_time=%.17g; max_iters=%d; KKT <= %.17g\n', ...
    p.complete_pairs,p.expected_pairs,n.check_interval,n.safeguard_decrease_fraction,c.max_time,c.max_iters,c.kkt_target);
if clean, fprintf(fid,'Joint relative-fit tolerance: %.17g\n',opts.fit_tolerance);
else, fprintf(fid,'Joint exact-fit profile omitted for noisy tensors.\n'); end
for field=fieldnames(policy).', fprintf(fid,'%s: %s\n',field{1},policy.(field{1})); end
end

function U=read_initial(folder,id)
path=fullfile(folder,'initials',[id '.mat']);
assert(isfile(path),'Missing original/guarded exact saved initial: %s.',path);
a=load(path,'U0'); assert(isfield(a,'U0'),'Initial file lacks U0: %s.',path); U=a.U0;
end
function path=runfile(folder,id,method)
path=fullfile(folder,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
end
function out=textcells(in)
if isempty(in), out={}; return; end
if ischar(in), out=cellstr(in); elseif isstring(in), out=cellstr(in(:)); else, out=cellstr(string(in(:))); end
out=out(:).';
end
function v=field_or(s,n,d)
v=d; if isfield(s,n), v=s.(n); end
end
function q=quartiles(x)
x=sort(x(isfinite(x))); q=NaN(1,3);
if isempty(x), return; end
h=1+(numel(x)-1)*[.25 .5 .75]; a=floor(h); b=ceil(h);
for i=1:3, q(i)=x(a(i))+(h(i)-a(i))*(x(b(i))-x(a(i))); end
end
function v=finite_median(x)
x=x(isfinite(x)); v=NaN; if ~isempty(x), v=median(x); end
end
function path=canonical(path), path=char(java.io.File(char(path)).getCanonicalPath()); end
function yes=samepath(a,b)
if ispc, yes=strcmpi(a,b); else, yes=strcmp(a,b); end
end
