function report = r4_check_io_storage()
%R4_CHECK_IO_STORAGE Check compact saving without any solver or toolbox.
% Uses deterministic synthetic metadata, temporary files and built-in MATLAB.
% Checks both an explicitly requested factor history and a median result
% whose offline metrics are complete but whose diagnostic copy still has x.
root=fileparts(mfilename('fullpath'));
saved_path=path;
path_cleanup=onCleanup(@()path(saved_path)); %#ok<NASGU>
addpath(fullfile(root,'revision'),'-begin');
folder=tempname;
[ok,message]=mkdir(folder);
assert(ok,'r4_check_io:TemporaryDirectory','%s',message);
folder_cleanup=onCleanup(@()remove_folder(folder)); %#ok<NASGU>

sample=synthetic_result();
original=sample;
first_file=fullfile(folder,'explicit_snapshots.mat');
r4_save_result(first_file,sample);
assert(isequaln(sample,original),'r4_check_io:InputChanged', ...
    'Saving changed the caller''s result structure.');
first=verify_saved(first_file,original);
assert(isequaln(first.trace.x,original.trace.x), ...
    'r4_check_io:SnapshotsLost','Explicit trace.x must be preserved.');

% Model rr2_trace_metrics: the uniform trace no longer needs snapshots,
% while the unused diagnostic copy still contains the old factor history.
sample.trace=rmfield(sample.trace,'x');
median_original=sample;
second_file=fullfile(folder,'offline_metrics_complete.mat');
r4_save_result(second_file,sample);
assert(isequaln(sample,median_original),'r4_check_io:InputChanged', ...
    'Saving changed the caller''s postprocessed result structure.');
second=verify_saved(second_file,median_original);
assert(~isfield(second.trace,'x') && ~isfield(second,'diagnostic_trace'), ...
    'r4_check_io:SnapshotsRetained','Completed median output retained a factor-history copy.');

first_info=dir(first_file); second_info=dir(second_file);
report=struct('passed',true,'cases',2, ...
    'explicit_trace_preserved',true,'offline_duplicate_removed',true, ...
    'input_unchanged',true,'only_result_variable',true, ...
    'small_files_use_v7',true, ...
    'file_bytes',[first_info.bytes,second_info.bytes]);
fprintf('Compact-result storage check passed (2 cases; no solver runs).\n');
end

function result=synthetic_result()
x=reshape(1:24,6,4)/20;
result=struct();
result.U0={x(1:2,1),x(3:4,1),x(5:6,1)};
result.factors={x(1:2,end),x(3:4,end),x(5:6,end)};
result.method='HFA-R-AF'; result.problem_id='synthetic_storage_check';
result.class_id=1; result.dataset=1; result.start=1;
result.init_seed=123; result.data_seed=456; result.xi=1e-10;
result.spec=struct('dims',[2,2,2],'rank',1,'noise_levels',[0,0]);
result.trace=struct('t',[0.01,0.02,0.03,0.04], ...
    'iter',0:3,'fit',[4,3,2,1],'F',[4,3,2,1]+1e-10, ...
    'kkt_rel',[1,0.1,0.01,1e-7],'is_accepted',true(1,4), ...
    'fit_direct',[4,3,2,1],'relative_residual_direct',[0.8,0.6,0.4,0.2], ...
    'factor_direction_error',[0.3,0.2,0.1,0.05], ...
    'factor_weight_error',[0.4,0.3,0.2,0.1],'x',x);
result.diagnostic_trace=result.trace;
result.metrics=struct('fit',1,'objective',1+1e-10, ...
    'kkt_rel',1e-7,'kkt_abs',2e-7,'relerr',0.2, ...
    'nonnegative',true,'finite',true);
result.factor_recovery=struct('direction_error',0.05, ...
    'weight_error',0.1,'no_zero_columns',true);
result.runtime=0.04; result.validation_time=0.001;
result.status='stopping_tolerance';
result.stopping=struct('rule','projected_kkt_relative_v1', ...
    'tolerance',1e-6,'relative_residual',1e-7,'satisfied',true);
result.work=struct('mttkrp',9,'function_evaluations',4);
result.details=struct();
result.details.options=struct('inner_tolerance',0.1,'max_iters',1000, ...
    'store_trace_factors',true,'custom_nested',struct('keep',17));
result.details.native_options=struct('MaxIter',1000,'TolFun',0);
result.details.native_output=struct('info',3,'iterations',4, ...
    'payload',struct('large_array',reshape(1:4096,64,64)));
result.details.f=[3,2,1]; result.details.fregu=[3,2,1]+1e-10;
result.details.t=[0.02,0.03,0.04]; result.details.kkt_rel=[0.1,0.01,1e-7];
result.details.rela_f=[0.5,1];
result.details.f_hat=[2.8,1.8,0.8]; % distinct HER-style surrogate; retain it
result.details.checkpoint_iters=[2,3];
result.details.checkpoint_f=[2,1]; result.details.candidate_f=[2,1];
result.details.reference_f=[2.1,1.1]; result.details.checkpoint_before_f=[4,2];
result.details.checkpoint_interval_sweeps=[2,1]; result.details.check_record=[false,false];
result.details.num_checks=2; result.details.num_rollbacks=0;
result.details.reference_failures=0; result.details.failed_check=struct();
result.details.reference_time=0.002;
result.details.lambda=reshape(1:9,3,3)/10;
result.details.gamma=reshape(1:9,3,3)/100;
result.details.adjustment_norm=reshape(1:9,3,3)/1000;
result.details.gamma_nonzero_calls=9; result.details.kkt_mttkrp=6;
result.details.operation_counts_complete=true;
end

function saved=verify_saved(filename,original)
loaded=load(filename);
assert(isequal(fieldnames(loaded),{'result'}), ...
    'r4_check_io:Variables','Saved MAT file must contain only result.');
saved=loaded.result;
removed_details={'native_output','f','fregu','t','kkt_rel','rela_f'};
expected=rmfield(original,'diagnostic_trace');
expected.details=rmfield(expected.details,removed_details);
expected.details.native_output_summary=struct('info',3,'iterations',4);
assert(isfield(saved,'storage_policy') && ...
    isequaln(rmfield(saved,'storage_policy'),expected), ...
    'r4_check_io:Preservation','A required value or an unapproved field changed.');
expected_removed=[{'diagnostic_trace'}, ...
    cellfun(@(name)['details.',name],removed_details,'UniformOutput',false)];
assert(isequal(sort(saved.storage_policy.discarded_fields),sort(expected_removed)), ...
    'r4_check_io:Audit','Discarded-field metadata is inaccurate.');
assert(strcmp(saved.storage_policy.schema,'compact_saved_result_v1') && ...
    strcmp(saved.storage_policy.mat_format,'-v7'), ...
    'r4_check_io:Format','Small results must use the compact v7 format.');
fid=fopen(filename,'rb');
assert(fid>=0,'r4_check_io:Read','Cannot inspect the test MAT file.');
file_cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=char(fread(fid,128,'*uint8').');
assert(contains(header,'MATLAB 5.0 MAT-file') && ~contains(header,'MATLAB 7.3 MAT-file'), ...
    'r4_check_io:Header','The small result was written in an unexpected MAT format.');
end

function remove_folder(folder)
if isfolder(folder), rmdir(folder,'s'); end
end
