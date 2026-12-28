function report = r4a_check_study()
%R4A_CHECK_STUDY Planner/pairing/storage checks; no native solver is run.
root=fileparts(fileparts(mfilename('fullpath'))); r4a_setup();
temporary=tempname; moved=[temporary,'_moved'];
cleanup=onCleanup(@()remove_folders({temporary,moved})); %#ok<NASGU>
s=struct('study_stage','screen','study_name','study_check','study_root',temporary, ...
    'dims',[8 8 8],'rank',2,'datasets',2,'starts',2,'seed',0, ...
    'study_include_hc',true,'study_selected_methods',{{}},'normalize_data',false);
screen=r4a_study_plan(s,root);
assert(~isfolder(temporary),'Planning must not create output directories.');
assert(numel(screen.jobs)==6 && screen.nominal_result_count==6*2*2*23);
assert(all(arrayfun(@(j)numel(j.cfg.methods)==23,screen.jobs)));
assert(all(arrayfun(@(j)sum(strcmp(j.cfg.methods,'AHALS-HC-N-BF'))==1,screen.jobs)));
assert(all(arrayfun(@(j)~j.cfg.halpern_safeguard && isempty(j.cfg.source_class_dir),screen.jobs)));
assert(screen.jobs(1).cfg.seed==screen.jobs(2).cfg.seed && ...
    screen.jobs(3).cfg.seed==screen.jobs(4).cfg.seed && ...
    screen.jobs(5).cfg.seed==screen.jobs(6).cfg.seed);
assert(all(arrayfun(@(j)j.cfg.primary_outputs_only,screen.jobs)));
% Confirm that matched clean/noisy cases really have the same latent draw.
a=screen.jobs(1).cfg; b=screen.jobs(2).cfg;
[Yclean,Uclean]=r4_generate_case(a.cases,a.seed+101000,false);
[Ynoisy,Unoisy]=r4_generate_case(b.cases,b.seed+101000,false);
assert(isequaln(Uclean,Unoisy) && ~isequaln(Yclean,Ynoisy));
s.study_stage='safeguard'; expect_error(@()r4a_study_plan(s,root),'R4A:StudySelection');
s.study_selected_methods={'AHALS-HFA-N-BF','AHALS-HA-R-AF'};
guarded=r4a_study_plan(s,root);
assert(numel(guarded.jobs)==6 && guarded.planned_solver_runs==6*2*2*2);
for k=1:6
    assert(isequaln(guarded.jobs(k).cfg.cases,screen.jobs(k).cfg.cases));
    assert(strcmp(guarded.jobs(k).source_dir,screen.jobs(k).cfg.output_dir));
    assert(guarded.jobs(k).cfg.share_source_instances);
    assert(isequal(guarded.jobs(k).reuse_methods,{'AHALS','HER','GN','L-BFGS-B'}));
end
s.study_stage='main'; main=r4a_study_plan(s,root);
assert(main.planned_solver_runs==0 && numel(main.jobs)==6);
assert(all(arrayfun(@(j)isequal(j.reuse_methods,j.cfg.methods),main.jobs)));
s.study_stage='inner'; s.study_inner_datasets=2; s.study_inner_starts=2;
inner=r4a_study_plan(s,root);
assert(numel(inner.jobs)==4*5);
assert(all(arrayfun(@(j)j.cfg.inner_iters==500 && j.cfg.check_interval==5 && ...
    j.cfg.halpern_safeguard && j.cfg.stop_tolerance==1e-6,inner.jobs)));
assert(isequal(unique([inner.jobs.case_id]),[1 3 4 6]));
assert(all(arrayfun(@(j)~any(ismember(j.cfg.methods,{'GN','L-BFGS-B'})),inner.jobs)));
same_delta=arrayfun(@(j)j.cfg.inner_tolerance==.1,inner.jobs);
assert(sum(same_delta)==4 && all(arrayfun(@(j)~isempty(j.reuse_dir),inner.jobs(same_delta))));
s.study_stage='rank25'; s.dims=[30 30 30]; s.rank=5;
rank25=r4a_study_plan(s,root);
assert(numel(rank25.jobs)==8 && all(arrayfun(@(j)j.cfg.cases.rank==25,rank25.jobs)));
assert(isequal(unique([rank25.jobs.case_id]),[3 4 5 6]));
for k=1:2:numel(rank25.jobs)
    on=rank25.jobs(k); off=rank25.jobs(k+1);
    assert(isempty(on.source_dir) && strcmp(off.source_dir,on.cfg.output_dir));
    assert(isequaln(on.cfg.cases,off.cfg.cases) && on.cfg.seed==off.cfg.seed);
end
s.study_stage='median'; s.study_median_source='main'; s.study_median_case=1;
median_plan=r4a_study_plan(s,root);
assert(numel(median_plan.jobs)==1 && isempty(median_plan.required_bases));
assert(strcmp(median_plan.jobs(1).operation,'median'));
bad=s; bad.study_selected_methods={'GN-HFA-N-BF'};
expect_error(@()r4a_study_plan(bad,root),'R4A:StudySelection');
bad=s; bad.study_selected_methods={'AHALS-HC-N-BF','AHALS-HC-E-AF'};
expect_error(@()r4a_study_plan(bad,root),'R4A:StudySelection');
% A compact chain remains resolvable when its complete parent is moved.
bank=fullfile(temporary,'bank'); derived=fullfile(temporary,'derived'); nested=fullfile(temporary,'nested');
mkdir(bank); mkdir(derived); mkdir(nested);
Y=reshape(1:8,[2 2 2]); Utrue={ones(2,1),ones(2,1),ones(2,1)};
generation=struct('seed',11,'spec',struct('rank',1)); provenance=struct('mode','fixture');
source=fullfile(bank,'instance.mat'); save(source,'Y','Utrue','generation','provenance','-v7');
first=fullfile(derived,'instance.mat'); second=fullfile(nested,'instance.mat');
r4a_save_instance_reference(first,source,generation,provenance);
r4a_save_instance_reference(second,first,generation,provenance);
assert(~ismember('Y',who('-file',first)) && ~ismember('Utrue',who('-file',first)));
loaded=r4a_load_instance(second); assert(isequal(loaded.Y,Y) && isequal(loaded.Utrue,Utrue));
movefile(temporary,moved);
loaded=r4a_load_instance(fullfile(moved,'nested','instance.mat'));
assert(isequal(loaded.Y,Y) && isequal(loaded.Utrue,Utrue));
changed=true; save(fullfile(moved,'bank','instance.mat'),'changed','-append');
expect_error(@()r4a_load_instance(fullfile(moved,'nested','instance.mat')),'R4A:InstanceChanged');
report=struct('passed',true,'screen_cases',6,'screen_methods',23, ...
    'screen_pairs_per_case',4,'inner_jobs',numel(inner.jobs),'rank25_jobs',8, ...
    'native_solvers_executed',false,'compact_reference_move_and_tamper_checks',true);
fprintf('Ordered study checks passed: six classes, explicit selection, pairing, rank25 and compact inputs; no native solver ran.\n');
end

function expect_error(action,identifier)
try
    action();
catch exception
    assert(strcmp(exception.identifier,identifier),'Unexpected error: %s',exception.identifier);
    return;
end
error('R4A:CheckExpectedError','Expected error %s.',identifier);
end

function remove_folders(folders)
for k=1:numel(folders)
    if isfolder(folders{k}), rmdir(folders{k},'s'); end
end
end
