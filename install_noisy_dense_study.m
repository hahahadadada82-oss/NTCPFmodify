function report = install_noisy_dense_study()
%INSTALL_NOISY_DENSE_STUDY Patch only the planner call in the existing launcher.
% Put this function and r4u_study_plan.m beside run_experiments.m, then call
% install_noisy_dense_study once. User configuration is preserved verbatim.
% Planning checks do not generate tensors, compile MEX, or run any solver.
root=fileparts(mfilename('fullpath'));
target=fullfile(root,'run_experiments.m');
assert(isfile(target) && isfile(fullfile(root,'r4u_study_plan.m')), ...
    'R4U:InstallLocation','Put both update functions beside run_experiments.m.');
addpath(root,'-begin');
addpath(fullfile(root,'revision'),'-begin');
addpath(fullfile(root,'allatonce'),'-begin');
r4a_setup();
signature_before=r4a_source_signature(root);
report=check_plans(root);

old=fileread(target);
pattern='(?<!\w)study_plan\s*=\s*r4a_study_plan\s*\(\s*settings\s*,\s*experiment_root\s*\)\s*;';
replacement='study_plan = r4u_study_plan(settings,experiment_root);';
hits=regexp(old,pattern);
backup='';
if isempty(hits)
    installed='(?<!\w)study_plan\s*=\s*r4u_study_plan\s*\(\s*settings\s*,\s*experiment_root\s*\)\s*;';
    assert(numel(regexp(old,installed))==1,'R4U:InstallLauncher', ...
        'Expected one study planner call. No launcher changes were made.');
    changed=false;
else
    assert(numel(hits)==1,'R4U:InstallLauncher', ...
        'Found multiple planner calls. No launcher changes were made.');
    updated=regexprep(old,pattern,replacement);
    backup=[target,'.before_noisy_dense_',datestr(now,'yyyymmdd_HHMMSS_FFF'),'.bak'];
    assert(~isfile(backup),'R4U:InstallBackup','Backup already exists: %s',backup);
    [ok,message]=copyfile(target,backup);
    assert(ok,'R4U:InstallBackup','Cannot preserve launcher backup: %s',message);
    temporary=[tempname(root),'.tmp'];
    cleanup=onCleanup(@()remove_temporary(temporary)); %#ok<NASGU>
    write_utf8(temporary,updated);
    assert(strcmp(fileread(target),old),'R4U:InstallConcurrentEdit', ...
        'The launcher changed during installation. No replacement was made.');
    [ok,message]=movefile(temporary,target,'f');
    assert(ok,'R4U:InstallWrite','Cannot replace launcher: %s',message);
    changed=true;
end
signature_after=r4a_source_signature(root);
assert(strcmp(signature_before,signature_after),'R4U:InstallSourceChanged', ...
    'Computational sources changed during installation; no historical manifest was altered.');
report.installed=true; report.launcher_changed=changed;
report.backup=backup; report.source_signature_unchanged=true;
fprintf('Noisy-dense study selection is ready: C02 + C04.\n');
fprintf('Planner checks passed; no tensor data or solver run was created.\n');
fprintf('Existing settings and computational source signature were preserved.\n');
if changed, fprintf('Launcher backup: %s\n',backup); end
fprintf('Edit settings in run_experiments.m: safeguard -> inner -> rank25.\n');
end

function report=check_plans(root)
temporary=tempname;
s=struct('study_stage','rank25','study_name','noisy_dense_plan_check', ...
    'study_root',temporary,'dims',[30 30 30],'rank',5,'study_rank',25, ...
    'datasets',2,'starts',2,'seed',1,'max_time',600, ...
    'study_noisy_levels',[3 3],'study_noise_distribution','gaussian', ...
    'study_selected_methods',{{'AHALS-HFA-N-BF','AHALS-HA-R-AF'}}, ...
    'study_inner_datasets',2,'study_inner_starts',2, ...
    'study_inner_cases',[2 4],'study_case_ids',[]);
original=r4a_study_plan(s,root);
assert(isequaln(r4u_study_plan(s,root),original), ...
    'R4U:PlanDefault','The original default high-rank plan must stay identical.');
s.study_case_ids=[2 4];
plan=r4u_study_plan(s,root);
assert(isequal(plan.case_ids,[2 4]) && numel(plan.jobs)==4, ...
    'R4U:PlanCases','Expected C02/C04 with one on/off pair each.');
assert(isequaln(plan.protocol,original.protocol) && plan.protocol.rank==5, ...
    'R4U:PlanProtocol','The saved parent study protocol must remain R5.');
assert(plan.nominal_result_count==96 && plan.planned_solver_runs==64, ...
    'R4U:PlanCounts','High-rank counts must include baseline reuse.');
for k=1:2:numel(plan.jobs)
    on=plan.jobs(k); off=plan.jobs(k+1); expected=.2;
    if on.case_id==4, expected=.95; end
    assert(strcmp(on.cfg.cases.kind,'dense') && on.cfg.cases.rank==25 && ...
        on.cfg.cases.collinearity==expected && isequal(on.cfg.cases.noise_levels,[3 3]), ...
        'R4U:PlanData','The selected dense/noisy high-rank case is incorrect.');
    assert(isempty(on.source_dir) && isempty(on.reuse_methods) && ...
        isempty(on.cfg.source_class_dir) && ~on.cfg.share_source_instances && ...
        on.cfg.halpern_safeguard && strcmp(on.cfg.acceptance,'periodic_window'), ...
        'R4U:PlanOn','The guarded high-rank job must generate new high-rank data.');
    assert(strcmp(off.source_dir,on.cfg.output_dir) && ...
        strcmp(off.reuse_dir,on.cfg.output_dir) && strcmp(off.dependency,on.key) && ...
        strcmp(off.cfg.source_class_dir,on.cfg.output_dir) && ...
        off.cfg.share_source_instances && ~off.cfg.halpern_safeguard && ...
        strcmp(off.cfg.acceptance,'always') && ...
        isequal(off.reuse_methods,{'AHALS','HER','GN','L-BFGS-B'}) && ...
        isequaln(on.cfg.cases,off.cfg.cases) && on.cfg.seed==off.cfg.seed, ...
        'R4U:PlanOff','The unchecked job must reuse its matching guarded inputs and baselines.');
    assert(numel(on.cfg.method_specs)==numel(on.cfg.methods) && ...
        isequal({on.cfg.method_specs.id},on.cfg.methods), ...
        'R4U:PlanMethods','The method metadata must match the selected methods.');
end
legacy=s; legacy.study_case_ids=4;
native_high=r4a_study_plan(legacy,root);
assert(isequaln(plan.jobs([plan.jobs.case_id]==4),native_high.jobs), ...
    'R4U:PlanCompatibility','C04 jobs must remain identical to the original planner.');
for stage={'safeguard','inner'}
    current=s; current.study_stage=stage{1};
    delegated=r4u_study_plan(current,root);
    assert(isequaln(delegated,r4a_study_plan(current,root)) && ...
        isequal(unique([delegated.jobs.case_id]),[2 4]), ...
        'R4U:PlanDelegation','Other stages must use the original case selection and pairing.');
end
assert(~isfolder(temporary),'R4U:PlanReadOnly','Planning must not create results.');
report=struct('passed',true,'case_ids',[2 4],'rank25_jobs',4, ...
    'parent_rank',5,'experiment_rank',25,'c04_jobs_unchanged',true, ...
    'native_solvers_executed',false);
end

function write_utf8(filename,content)
[fid,message]=fopen(filename,'w','n','UTF-8');
assert(fid>=0,'R4U:InstallWrite','Cannot write launcher: %s',message);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',content);
end

function remove_temporary(filename)
if isfile(filename), delete(filename); end
end
