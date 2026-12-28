function report = r4u_check_guard_ablation(root)
%R4U_CHECK_GUARD_ABLATION Small planning/provenance checks, no solver runs.
% Fixtures never generate tensors, compile native dependencies, or execute
% AHALS. They check scope, pairing configuration and early resume/input gates.
if nargin<1 || isempty(root), root=fileparts(mfilename('fullpath')); end
r4a_setup();
folder=tempname; mkdir(folder);
cleanup=onCleanup(@()remove_folder(folder)); %#ok<NASGU>
s=fixture_settings(folder);
plan=r4u_guard_ablation_plan(s,root);
checks=struct();
assert(isequal(plan.case_ids,[2 4]) && numel(plan.jobs)==4 && ...
    plan.planned_solver_runs==90 && plan.nominal_result_count==90, ...
    'R4U:GuardAblationCheck','Two cases, five H configurations and two 3x3 arms must give 90 runs.');
checks.pilot_count=true;
on=plan.jobs(arrayfun(@(j)j.cfg.halpern_safeguard,plan.jobs));
assert(isequal(plan.q_values,10) && numel(on)==2 && ...
    all(arrayfun(@(j)j.cfg.check_interval==10,on)), ...
    'R4U:GuardAblationCheck','The ablation must not silently add the old q=5.');
checks.exact_requested_intervals=true;
assert(numel(plan.methods_by_case.C02)==3 && numel(plan.methods_by_case.C04)==2 && ...
    isequal(plan.excluded_methods_by_case.C02,{'AHALS'}) && ...
    isequal(plan.excluded_methods_by_case.C04,{'HER'}) && ...
    isequal(plan.requested_methods_by_case,s.study_methods_by_case) && ...
    isequal(plan.required_bases,{'AHALS'}), ...
    'R4U:GuardAblationCheck','The original method mapping must survive explicit H-only filtering.');
for k=1:numel(plan.jobs)
    cfg=plan.jobs(k).cfg;
    assert(all([cfg.method_specs.is_halpern]) && ...
        all(strcmp({cfg.method_specs.base_method},'AHALS')) && ...
        isempty(plan.jobs(k).reuse_methods) && cfg.resume && ...
        cfg.share_source_instances && ~cfg.store_trace_factors && ...
        cfg.safeguard_decrease_fraction==s.safeguard_decrease_fraction, ...
        'R4U:GuardAblationCheck','A fresh, compact H-only job with the configured decrease fraction is required.');
end
checks.explicit_method_scope=true;
fields={'cases','seed','datasets','starts','xi','normalize_data','max_time', ...
    'max_iters','stop_tolerance','inner_tolerance','inner_iters', ...
    'source_class_dir','safeguard_decrease_fraction'};
for id=plan.case_ids
    jobs=plan.jobs([plan.jobs.case_id]==id);
    left=jobs(strcmp({jobs.mode},'off')).cfg;
    right=jobs(strcmp({jobs.mode},'on_q010')).cfg;
    for k=1:numel(fields)
        field=fields{k};
        assert(isequaln(left.(field),right.(field)), ...
            'R4U:GuardAblationCheck','On/off input or budget differs in %s.',field);
    end
    expected=fullfile(s.study_root,s.study_name,'01_screen',left.study_case_tag);
    assert(strcmp(left.source_class_dir,expected), ...
        'R4U:GuardAblationCheck','The exact original screen input directory must be retained.');
end
checks.paired_inputs_and_budgets=true;
assert(~isfolder(plan.stage_directory),'R4U:GuardAblationCheck','Planning must not create an output directory.');
dry_settings=s; dry_settings.action='plan';
dry=silent_run(dry_settings,root,plan);
assert(~dry.solver_called && ~isfolder(plan.stage_directory), ...
    'R4U:GuardAblationCheck','Plan mode must not create files or launch solvers.');
checks.read_only_plan=true;

formal=s; formal.study_ablation_name='ref1_formal';
formal.study_ablation_datasets=10; formal.study_ablation_starts=10;
full=r4u_guard_ablation_plan(formal,root);
assert(full.planned_solver_runs==1000 && ...
    ~strcmp(full.stage_directory,plan.stage_directory), ...
    'R4U:GuardAblationCheck','The 10x10 experiment needs 1000 runs in its own directory.');
both=s; both.study_q_values=[5 10];
two=r4u_guard_ablation_plan(both,root);
assert(two.planned_solver_runs==135 && numel(two.jobs)==6 && isequal(two.q_values,[5 10]), ...
    'R4U:GuardAblationCheck','Adding q=5 must give exactly the three requested 3x3 arms.');
checks.formal_and_multiperiod_counts=true;
bad=s; bad.study_ablation_datasets=11;
expect_error(@()r4u_guard_ablation_plan(bad,root),'R4U:GuardAblationSubset');
% The caller selects a fixed theta in (0,1]; no particular interior
% value is privileged. Check both arms, names and frozen exact identity.
for theta=[eps,.1,.17,.37,.5,.95,1]
    fraction=s; fraction.safeguard_decrease_fraction=theta;
    candidate=r4u_guard_ablation_plan(fraction,root);
    assert(candidate.safeguard_decrease_fraction==theta && ...
        candidate.identity.safeguard_decrease_fraction==theta && ...
        all(arrayfun(@(j)j.cfg.safeguard_decrease_fraction==theta,candidate.jobs)) && ...
        candidate.planned_solver_runs==plan.planned_solver_runs, ...
        'R4U:GuardAblationCheck','The selected theta must reach every paired job unchanged.');
    if theta==1
        assert(isequaln(candidate.identity,plan.identity), ...
            'R4U:GuardAblationCheck','Historical theta=1 plan identity must be preserved.');
    else
        assert(~isequaln(candidate.identity,plan.identity) && ...
            ~isequal({candidate.jobs.key},{plan.jobs.key}), ...
            'R4U:GuardAblationCheck','Distinct theta settings need distinct job identities.');
    end
end
for invalid={0,-.1,1.01,Inf,NaN,[],[.2 .3],.5+1i,'0.5'}
    bad=s; bad.safeguard_decrease_fraction=invalid{1};
    expect_error(@()r4u_guard_ablation_plan(bad,root),'R4U:GuardAblationFraction');
end
checks.configurable_fraction=true;
bad=s; bad.study_methods_by_case.C04={'HER'};
expect_error(@()r4u_guard_ablation_plan(bad,root),'R4U:GuardAblationMethods');
checks.scope_validation=true;

% A missing original input fails before any ablation output is created.
expect_error(@()silent_run(s,root,plan),'R4U:GuardAblationSource');
assert(~isfolder(plan.stage_directory),'R4U:GuardAblationCheck', ...
    'Missing source inputs must not leave a new experiment manifest.');
checks.missing_source_preflight=true;

% Freeze a planner-only fixture. A changed plan must be rejected before any
% source loading or solver invocation; a matching new call must request resume.
mkdir(plan.stage_directory);
save(fullfile(plan.stage_directory,'ablation_manifest.mat'),'plan','-v7');
changed=s; changed.action='resume'; changed.study_ablation_starts=2;
changed_plan=r4u_guard_ablation_plan(changed,root);
expect_error(@()silent_run(changed,root,changed_plan),'R4U:GuardAblationChanged');
changed=s; changed.action='resume'; changed.study_q_values=[5 10];
changed_plan=r4u_guard_ablation_plan(changed,root);
expect_error(@()silent_run(changed,root,changed_plan),'R4U:GuardAblationChanged');
changed=s; changed.action='resume'; changed.safeguard_decrease_fraction=.37;
changed_plan=r4u_guard_ablation_plan(changed,root);
expect_error(@()silent_run(changed,root,changed_plan),'R4U:GuardAblationChanged');
expect_error(@()silent_run(s,root,plan),'R4U:GuardAblationExists');
loaded=load(fullfile(plan.stage_directory,'ablation_manifest.mat'),'plan');
assert(isequaln(loaded.plan.identity,plan.identity),'R4U:GuardAblationCheck', ...
    'Rejected new/resume calls must preserve the existing experiment identity.');
checks.frozen_resume_identity=true;
report=struct('passed',all(structfun(@(x)logical(x),checks)), ...
    'checks',checks,'solver_runs',0,'nominal_pilot_runs',90, ...
    'nominal_formal_runs',1000, ...
    'scope','Planner, input-preflight and resume-identity checks only; no numerical solver ran.');
assert(report.passed,'R4U:GuardAblationCheck','A guard ablation check failed.');
fprintf('Reference-decrease ablation checks passed: configurable theta, H-only scope, exact q list, paired subsets and frozen provenance; no solver ran.\n');
end

function s=fixture_settings(folder)
s=struct('study_stage','safeguard_ablation','action','new', ...
    'study_name','guard_ablation_fixture','study_root',fullfile(folder,'source_bank'), ...
    'study_selection_name','selected_fixture','study_case_ids',[2 4], ...
    'study_ablation_name','ref1_pilot','study_ablation_datasets',3, ...
    'study_ablation_starts',3,'study_q_values',10,'check_interval',5, ...
    'safeguard_decrease_fraction',1,'datasets',10,'starts',10,'seed',1, ...
    'max_iters',1000,'max_time',600,'kkt_tolerance',1e-6, ...
    'output_root',fullfile(folder,'results'));
s.study_methods_by_case=struct();
s.study_methods_by_case.C02={'AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HFA-E-BF','AHALS'};
s.study_methods_by_case.C04={'AHALS-HA-R-AF','AHALS-HFB-E-AF','HER'};
end

function report=silent_run(settings,root,plan)
report=struct();
captured=evalc('report=r4u_run_guard_ablation(settings,root,plan);'); %#ok<NASGU>
end

function expect_error(callback,identifier)
try
    callback();
catch exception
    assert(strcmp(exception.identifier,identifier),'R4U:GuardAblationCheck', ...
        'Expected %s, received %s: %s',identifier,exception.identifier,exception.message);
    return;
end
error('R4U:GuardAblationCheck','Expected failure %s did not occur.',identifier);
end

function remove_folder(folder)
if isfolder(folder), rmdir(folder,'s'); end
end
