function report = run_paper_experiments(profile,action,options)
%RUN_PAPER_EXPERIMENTS Reproduce one synthetic experiment from the paper.
% A PLAN requires no data or native solver. NEW, RESUME and ANALYZE use
% separate destinations. ANALYZE reads saved records without solver calls.
if nargin<1 || isempty(profile), profile='screen'; end
if nargin<2 || isempty(action), action='plan'; end
if nargin<3 || isempty(options), options=struct(); end
profile=validatestring(profile,{'screen','highcol','inner_c02','inner_c04', ...
    'safeguard_c02','safeguard_c04','rank25_c02','rank25_c04','rank25_c04_bf','safeguard_c04_r25'});
action=validatestring(action,{'plan','new','resume','analyze'});
allowed={'results_root','screen_root','rank25_source','highcol_root', ...
    'tensorlab_root','lbfgsb_root','mingw_root'};
assert(isstruct(options)&&isscalar(options)&&all(ismember(fieldnames(options),allowed)), ...
    'Paper:Options','Specify a scalar structure with fields listed in README.md.');

root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'allatonce'),'-begin'); r4a_setup();
base=absolute_path(root,option(options,'results_root',fullfile(root,'allatonce','results')));
study='paper_revision_6classes_seed1_t600_noise3_3';
default_screen=fullfile(base,'studies',study,'01_screen');
screen_bank=absolute_path(root,option(options,'screen_root',default_screen));
baselines={'AHALS','HER','GN','L-BFGS-B'};
low_variants={'AHALS-HFA-E-BF','AHALS-HFB-E-BF','AHALS-HFB-R-AF'};
high_variants={'AHALS-HFB-E-BF','AHALS-HFB-E-AF'};
s=struct('study_name',study,'study_root',fullfile(base,'studies'), ...
    'dims',[200 200 200],'rank',5,'datasets',10,'starts',10,'seed',1, ...
    'xi',1e-30,'normalize_data',false,'zero_fraction',0.8, ...
    'study_noisy_levels',[3 3],'study_noise_distribution','half-normal', ...
    'max_iters',1000,'max_time',600,'kkt_tolerance',1e-6,'inner_tolerance',0.1, ...
    'inner_iters',500,'check_interval',5,'lbfgs_memory',10,'cg_max_iters',15,'cg_tol',1e-6, ...
    'safeguard_decrease_fraction',0.1,'study_include_hc',true);
plan=r4a_study_plan(s,root);
cfgs={plan.jobs.cfg};  % Immutable source of the six rank-five configurations.
supplement=fullfile(base,'paper_supplements');
high_bank=absolute_path(root,option(options,'highcol_root',fullfile(supplement,'highcol_kkt1e4')));
view_dirs={}; off_dir='';
switch profile
    case 'screen'
        jobs=cfgs;
    case 'highcol'
        jobs={};
        for id=[3 4]
            c=cfgs{id}; c=with_bank(c,screen_bank);
            c=threshold(c,1e-4); c=destination(c,fullfile(supplement,'highcol_kkt1e4'));
            jobs{end+1}=c; %#ok<AGROW>
        end
    case {'inner_c02','inner_c04'}
        if strcmp(profile,'inner_c02')
            id=2; methods=[{'AHALS','HER'},low_variants];
            % Use the original screen for the 0.1 row and GN/L-BFGS-B controls.
            view_dirs={fullfile(screen_bank,cfgs{id}.study_case_tag)};
        else
            id=4; methods=[{'HER'},high_variants];
            view_dirs={fullfile(high_bank,cfgs{id}.study_case_tag)};
        end
        jobs={};
        for delta=[0.3,0.01,1e-4]
            c=with_bank(cfgs{id},screen_bank); c.methods=methods;
            c.inner_tolerance=delta;
            if id==4, c=threshold(c,1e-4); end
            c=destination(c,fullfile(supplement,profile,['delta_',tag(delta)]));
            jobs{end+1}=c; %#ok<AGROW>
        end
    case {'safeguard_c02','safeguard_c04'}
        if strcmp(profile,'safeguard_c02')
            c=cfgs{2}; c.methods=low_variants; c.datasets=5; c.starts=5;
            off_dir=fullfile(screen_bank,c.study_case_tag);
        else
            c=threshold(cfgs{4},1e-4); c.methods=high_variants;
            off_dir=fullfile(high_bank,c.study_case_tag);
        end
        c.source_class_dir=off_dir; c.share_source_instances=true;
        c.halpern_safeguard=true;
        jobs={destination(c,fullfile(supplement,profile,'on_q005'))};
    case {'rank25_c02','rank25_c04','rank25_c04_bf','safeguard_c04_r25'}
        if strcmp(profile,'rank25_c02'), id=2; else, id=4; end
        s.rank=25; s.study_case_ids=id;
        high_rank=r4a_study_plan(s,root); c=high_rank.jobs(1).cfg;
        if id==2
            c.methods=[baselines,low_variants];
        else
            c.methods=[baselines,{'AHALS-HFB-E-AF'}];
            c=threshold(c,1e-4);
        end
        c.inner_tolerance=0.1;
        rank_source=option(options,'rank25_source','');
        if ismember(profile,{'rank25_c04_bf','safeguard_c04_r25'})
            if isempty(rank_source)
                rank_source=fullfile(supplement,'rank25_c04',c.study_case_tag);
            end
            if strcmp(profile,'rank25_c04_bf')
                % Use the same inputs. The five-method timing target stays fixed.
                c.methods={'AHALS-HFB-E-BF'};
            else
                c.methods={'AHALS-HFB-E-AF'}; c.halpern_safeguard=true;
                off_dir=absolute_path(root,rank_source);
            end
        end
        if ~isempty(rank_source)
            c.source_class_dir=absolute_path(root,rank_source);
            c.share_source_instances=true;
        end
        c=destination(c,fullfile(supplement,profile));
        jobs={c};
end
for k=1:numel(jobs)
    c=jobs{k};
    specs=cellfun(@r4a_method_spec,c.methods,'UniformOutput',false);
    c.method_specs=reshape([specs{:}],[],1); c.resume=true; jobs{k}=r4a_options(c);
end
outdirs=cellfun(@(c)c.output_dir,jobs,'UniformOutput',false);
report=struct('profile',profile,'action',action,'jobs',{jobs}, ...
    'output_dirs',{outdirs},'screen_references',{view_dirs});
fprintf('\nPaper experiment: %s | %s\n',profile,action);
for k=1:numel(jobs)
    c=jobs{k};
    fprintf('  %s | %dx%d x %d methods | R=%d KKT=%.2g inner=%.4g guard=%d q=%d theta=%.4g\n', ...
        c.study_case_tag,c.datasets,c.starts,numel(c.methods),c.cases.rank, ...
        c.stop_tolerance,c.inner_tolerance,c.halpern_safeguard,c.check_interval,c.safeguard_decrease_fraction);
    fprintf('    %s\n    Output: %s\n',strjoin(c.methods,', '),c.output_dir);
    if ~isempty(c.source_class_dir), fprintf('    Saved inputs: %s\n',c.source_class_dir); end
end
if strcmp(action,'plan'), return; end

exists=cellfun(@(p)isfile(fullfile(p,'manifest.mat')),outdirs);
if strcmp(action,'new')
    assert(~any(exists) && ~any(cellfun(@isfolder,outdirs)),'Paper:AlreadyStarted','Use resume or choose a new results_root.');
elseif strcmp(action,'resume')
    assert(any(exists),'Paper:NotStarted','No planned manifest exists. Use new.');
end
if any(strcmp(action,{'new','resume'}))
    bases={};
    for k=1:numel(jobs)
        bases=[bases,{jobs{k}.method_specs.base_method}]; %#ok<AGROW>
        b=jobs{k}.source_class_dir;
        if ~isempty(b), assert(isfile(fullfile(b,'manifest.mat')), ...
            'Paper:InputBank','Complete the source screen or set its actual directory: %s',b); end
    end
    if ~isempty(view_dirs), assert(isfile(fullfile(view_dirs{1},'manifest.mat')), ...
        'Paper:ReferenceScreen','Missing matched 0.1 reference. Complete the screen or highcol preset first.'); end
    prepare_engines(root,options,unique(bases,'stable'));
end

for k=1:numel(jobs)
    if strcmp(action,'analyze')
        files=dir(fullfile(jobs{k}.output_dir,'runs','*.mat'));
        if ~exists(k) || ~any(~contains({files.name},'.partial.'))
            warning('Paper:NoSavedRuns','No completed runs in %s.',jobs{k}.output_dir);
            continue;
        end
        r4a_analyze(jobs{k}.output_dir);
    else
        r4u_run_class1(jobs{k});
    end
end
if ~isempty(off_dir) && isfile(fullfile(outdirs{1},'quality_by_run.csv')) && ...
        isfile(fullfile(off_dir,'allatonce_analysis.mat'))
    report.guard=r4a_compare_guarded(outdirs{1},off_dir, ...
        fullfile(supplement,profile,'comparison'));
end
if startsWith(profile,'inner_')
    report.inner_summary=inner_summary(jobs,view_dirs,fullfile(supplement,profile));
end
for k=1:numel(jobs)
    if isfile(fullfile(jobs{k}.output_dir,'quality_by_run.csv'))
        paper_paired_summary(jobs{k}.output_dir);
    end
end
end

function c=with_bank(c,bank)
c.source_class_dir=fullfile(bank,c.study_case_tag);
c.share_source_instances=true;
end

function c=threshold(c,value)
c.stop_tolerance=value; c.kkt_target=value;
end

function c=destination(c,folder)
c.output_dir=fullfile(folder,c.study_case_tag);
[~,nm]=fileparts(folder);
c.suite=['paper_',nm,'_',c.study_case_tag];
end

function out=inner_summary(jobs,view_dirs,destination_dir)
out=table();
folders=[cellfun(@(c)c.output_dir,jobs,'UniformOutput',false),view_dirs];
for k=1:numel(folders)
    file=fullfile(folders{k},'quality_summary.csv');
    if ~isfile(file), continue; end
    x=readtable(file,'TextType','string');
    if k<=numel(jobs), delta=jobs{k}.inner_tolerance; source="inner sweep";
    else
        delta=0.1; source="matched 0.1 reference";
        controls=["AHALS","HER","GN","L-BFGS-B"];
        x=x(ismember(x.method,[reshape(string(jobs{1}.methods),1,[]),controls]),:);
    end
    x=addvars(x,repmat(delta,height(x),1),repmat(source,height(x),1), ...
        'Before',1,'NewVariableNames',{'inner_tolerance','source'});
    if isempty(out), out=x; else, out=[out;x]; end
end
if ~isempty(out) && ~isfolder(destination_dir), mkdir(destination_dir); end
if ~isempty(out), writetable(out,fullfile(destination_dir,'inner_tolerance_summary.csv')); end
end

function prepare_engines(root,o,bases)
mingw_root=char(option(o,'mingw_root','')); %#ok<NASGU>
lbfgsb_root=char(option(o,'lbfgsb_root','')); %#ok<NASGU>
tensorlab_root=char(option(o,'tensorlab_root','')); %#ok<NASGU>
if ~isempty(lbfgsb_root), lbfgsb_root=absolute_path(root,lbfgsb_root); end
if ~isempty(tensorlab_root), tensorlab_root=absolute_path(root,tensorlab_root); end
requirements_selected_bases=bases; %#ok<NASGU>
requirements;
end

function p=absolute_path(root,p)
p=char(p);
assert(~isempty(p),'Paper:Path','A results or input path cannot be empty.');
if ~java.io.File(p).isAbsolute(), p=fullfile(root,p); end
end

function value=option(s,key,default)
if isfield(s,key), value=s.(key); else, value=default; end
end

function s=tag(x)
s=strrep(sprintf('%.12g',x),'.','p');
end
