function report = r4a_check_protocol_analysis()
%R4A_CHECK_PROTOCOL_ANALYSIS Check reporting denominators and input pairing.
% Small saved-result fixtures only; no native solver, MEX or timing trial.
r4a_setup();
folder=tempname; mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
guard_rows=repmat(r4a_safeguard_row(),4,1);
for j=1:3
    result=guard_fixture(j);
    guard_rows(j)=r4a_safeguard_row(result,10,1e-6);
end
result=guard_fixture(2); result.method='HER'; result.halpern_safeguard=false;
guard_rows(4)=r4a_safeguard_row(result,10,1e-6);
inconsistent=guard_fixture(3); inconsistent.details.num_completed_checks=7;
inconsistent.details.num_rollbacks=0;
bad=r4a_safeguard_row(inconsistent,10,1e-6);
assert(~bad.counter_valid && bad.completed_checks==3 && bad.rejected_checks==2, ...
    'R4A:GuardReportCounterMismatch','Inconsistent summary counters were silently accepted.');
fallback=guard_fixture(2); fallback.details=rmfield(fallback.details,'num_checks');
fallback.work=struct('window_checks',2);
known=r4a_safeguard_row(fallback,10,1e-6);
assert(known.counter_valid && known.attempted_checks==2, ...
    'R4A:GuardReportCounterFallback','An explicit work counter was not used when details lacks attempts.');
guard_report=r4a_safeguard_report(folder,guard_rows);
s=guard_report.summary;
assert(height(guard_report.runs)==3 && height(s)==1 && ...
    s.checked_runs==2 && s.no_completed_check_runs==1 && ...
    s.zero_rejection_checked_runs==1 && s.zero_rejection_checked_fraction==0.5, ...
    'R4A:GuardReportDenominator','Unchecked/no-check runs entered the zero-rejection denominator.');
assert(s.completed_checks==5 && s.attempted_checks==6 && s.rejected_checks==2 && ...
    abs(s.pooled_rejection_fraction-0.4)<eps && s.known_reference_failures==1, ...
    'R4A:GuardReportChecks','Attempted and completed check counts were mixed.');
assert(abs(s.pooled_safeguard_time_fraction-4/30)<eps && ...
    abs(s.run_rejection_max-2/3)<eps, ...
    'R4A:GuardReportTiming','Nested reference time was double counted or rejection tails were lost.');

% The primary objective CSV must keep the raw values, including zero/NaN.
method='AHALS-HFA-N-BF';
quality=table(repmat({''},4,1),ones(4,1),(1:4)',repmat({method},4,1), ...
    repmat({'fixture'},4,1),logical([1;0;1;0]),ones(4,1),(1:4)', ...
    [4;1;0;NaN],[0.1;NaN;0.3;NaN],[0.05;0.2;0.15;NaN], ...
    logical([1;1;1;0]),logical([1;0;1;0]), ...
    repmat({'last_in_budget'},4,1),'VariableNames',{ ...
    'problem','dataset','start','method','status','kkt_success','last_record_time', ...
    'iterations_within_budget','f_data_last_within_budget','factor_direction_error', ...
    'factor_weight_error','factor_recovery_available','factor_no_zero_columns', ...
    'factor_recovery_endpoint'});
for j=1:4, quality.problem{j}=sprintf('c01_d001_i%03d',j); end
clean=fullfile(folder,'clean'); noisy=fullfile(folder,'noisy'); mkdir(clean); mkdir(noisy);
r4a_endpoint_distributions(quality,{method},clean,'clean fixture',false);
noise_report=r4a_endpoint_distributions(quality,{method},noisy,'noisy fixture',true);
saved=readtable(fullfile(clean,'endpoint_distribution_by_run.csv'));
assert(isequaln(saved.f_data_last_within_budget,[4;1;0;NaN]), ...
    'R4A:EndpointRaw','Raw objective values were normalized, shifted or imputed.');
assert(~isfile(fullfile(clean,'all_methods_factor_recovery_distribution.pdf')) && ...
    isfile(fullfile(noisy,'all_methods_factor_recovery_distribution.pdf')), ...
    'R4A:EndpointNoise','Factor-distribution figure must be added only in noisy cases.');
direction=noise_report.summary(strcmp(noise_report.summary.metric,'factor_direction_error'),:);
assert(direction.finite_count==2 && direction.unavailable_or_invalid_count==2, ...
    'R4A:EndpointMissing','Missing/invalid factor errors were not explicitly counted.');

% Three pairs exercise joint success, guarded-only and unchecked-only paths.
on_dir=fullfile(folder,'on'); off_dir=fullfile(folder,'off');
for entry={on_dir,off_dir}
    mkdir(entry{1}); mkdir(fullfile(entry{1},'instances')); mkdir(fullfile(entry{1},'initials'));
end
cfg=r4a_class1_config('pilot'); cfg.methods={'AHALS',method};
cfg.cases.dims=[2,3,4]; cfg.cases.rank=1; cfg.datasets=1; cfg.starts=3;
cfg.max_time=10; cfg.halpern_safeguard=true;
cfg=r4a_options(cfg);
source_signature='fixed-fixture-source'; %#ok<NASGU>
save(fullfile(on_dir,'manifest.mat'),'cfg','source_signature','-v7');
cfg.halpern_safeguard=false;
save(fullfile(off_dir,'manifest.mat'),'cfg','source_signature','-v7');
Utrue={ones(2,1),ones(3,1),ones(4,1)}; Y=ones(2,3,4); %#ok<NASGU>
generation=struct('spec',cfg.cases,'seed',cfg.seed); %#ok<NASGU>
for entry={on_dir,off_dir}
    save(fullfile(entry{1},'instances','c01_d001.mat'),'Y','Utrue','generation','-v7');
    for j=1:3
        U0=cellfun(@(u)u*j,Utrue,'UniformOutput',false); %#ok<NASGU>
        save(fullfile(entry{1},'initials',sprintf('c01_d001_i%03d.mat',j)),'U0','-v7');
    end
end
a=quality(1:3,:); b=a;
a.kkt_success=logical([1;1;0]); b.kkt_success=logical([1;0;1]);
a.time_to_kkt=[2;3;Inf]; b.time_to_kkt=[1;Inf;4];
a.f_data_last_within_budget=[1.5;1.5;2]; b.f_data_last_within_budget=[1;2;1];
report=struct('quality',a); save(fullfile(on_dir,'allatonce_analysis.mat'),'report','-v7');
report=struct('quality',b); save(fullfile(off_dir,'allatonce_analysis.mat'),'report','-v7');
comparison=r4a_compare_guarded(on_dir,off_dir,fullfile(folder,'comparison'));
c=comparison.summary;
assert(c.pairs==3 && c.both_success==1 && c.on_only_success==1 && ...
    c.off_only_success==1 && c.neither_success==0 && c.time_ratio_median==2, ...
    'R4A:GuardCompareCensoring','Failures entered the paired timing ratio.');
assert(c.finite_f_data_pairs==3 && c.f_data_difference_median==0.5, ...
    'R4A:GuardCompareQuality','Unsuccessful runs were dropped from endpoint quality.');
U0{1}(1)=U0{1}(1)+1; %#ok<NASGU>
save(fullfile(off_dir,'initials','c01_d001_i003.mat'),'U0','-v7');
expect_error(@()r4a_compare_guarded(on_dir,off_dir,fullfile(folder,'invalid_comparison')), ...
    'R4A:GuardCompareInitial');
report=struct('passed',true,'guarded_runs',3,'checked_runs',2, ...
    'pooled_rejection_fraction',0.4,'paired_success_categories_checked',true, ...
    'raw_objective_preserved',true,'noisy_only_factor_plot',true, ...
    'changed_actual_initial_point_rejected',true);
fprintf('Protocol analysis fixtures passed; no native solver was run.\n');
end

function result=guard_fixture(j)
record={[],[0,0],[1,0,1]}; attempts=[0,2,4]; times=[0,1,3];
details=struct('check_interval',5,'num_checks',attempts(j), ...
    'num_completed_checks',numel(record{j}),'num_rollbacks',sum(record{j}), ...
    'check_record',record{j},'reference_failures',double(j==3), ...
    'coefficient_fallbacks',0,'safeguard_time',times(j),'reference_time',0.5*times(j));
trace=struct('t',[0.01;1],'iter',[0;1],'kkt_rel',[1;1e-7], ...
    'is_accepted',true(2,1));
result=struct('method','AHALS-HFA-N-BF','halpern_safeguard',true, ...
    'problem_id',sprintf('c01_d001_i%03d',j),'dataset',1,'start',j, ...
    'runtime',10,'status','fixture','details',details,'trace',trace);
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=strcmp(exception.identifier,identifier);
    if ~caught, rethrow(exception); end
end
assert(caught,'R4A:ProtocolCheck','Expected error %s.',identifier);
end
