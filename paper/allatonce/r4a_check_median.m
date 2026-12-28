function report = r4a_check_median()
%R4A_CHECK_MEDIAN Validate actual-run selection, censoring, and pair identity.
% Pure saved-data fixture: no external engine, MEX, or tensor generation.
r4a_setup();
folder=tempname; mkdir(folder); mkdir(fullfile(folder,'runs'));
guard=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
cfg=r4a_class1_config('pilot');
cfg.methods={'AHALS','GN'}; cfg.starts=4; cfg.datasets=1; cfg.max_time=1;
save(fullfile(folder,'manifest.mat'),'cfg','-v7');
fits=[4,1,3,2;2,6,4,8];
for k=1:2
    for j=1:4
        result=struct('method',cfg.methods{k},'problem_id',sprintf('c01_d001_i%03d',j), ...
            'class_id',1,'dataset',1,'start',j,'xi',cfg.xi,'normY2',2, ...
            'U0',{{j*ones(2,1),j*ones(2,1),j*ones(2,1)}}, ...
            'runtime',1.5,'status','stopping_tolerance', ...
            'stopping',struct('rule',cfg.stopping_rule,'tolerance',cfg.stop_tolerance), ...
            'trace',struct('t',[0.1;0.2+0.05*j;1.5],'iter',[0;1;2], ...
            'fit',[10;fits(k,j);0],'kkt_rel',[1;0.01;1e-9], ...
            'is_accepted',true(3,1)));
        filename=fullfile(folder,'runs',[result.problem_id,'_',regexprep(result.method,'[^a-zA-Z0-9]','_'),'.mat']);
        save(filename,'result','-v7');
    end
end
actual=r4a_plot_median(folder,cfg.methods,1,struct('axis','both'));
% AHALS central ranks are starts4/3 -> choose3. GN central starts3/2 ->2.
assert(isequal(actual.selection.selected_start,[3;2]), ...
    'R4U:MedianFixture','Representative central-run selection is incorrect.');
assert(isequal(actual.selection.f_data,[3;6]) && ...
    all(actual.endpoints.f_data>0) && ~any(actual.endpoints.kkt_success), ...
    'R4U:MedianFixture','Out-of-budget endpoint values leaked into selection or success.');
for k=1:2
    h=actual.curves{k};
    assert(numel(h.t)==2 && h.t(end)<cfg.max_time && ...
        abs(h.relative_residual(end)-sqrt(actual.selection.f_data(k)))<1e-12, ...
        'R4U:MedianFixture','A curve was prolonged or its relative residual is incorrect.');
end
assert(numel(actual.figures)==2 && all(cellfun(@isfile,actual.figures)));
% An altered paired initialization must be rejected before plotting.
filename=fullfile(folder,'runs','c01_d001_i001_GN.mat');
data=load(filename,'result'); result=data.result;
result.U0{1}(1)=result.U0{1}(1)+1;
save(filename,'result','-v7');
rejected=false;
try
    r4a_plot_median(folder,cfg.methods,1);
catch cause
    assert(strcmp(cause.identifier,'R4U:MedianPairing'));
    rejected=true;
end
assert(rejected,'R4U:MedianFixture','Mismatched paired starts were accepted.');
report=struct('passed',true,'selected_starts',[3,2], ...
    'budget_censoring_preserved',true,'actual_support_preserved',true, ...
    'shared_initialization_checked',true,'requires_external_solver',false);
end
