%% 统一实验入口：修改下面的配置区，然后点击 Run / 按 F5
% 文件放在仓库根目录，与 requirements.m 同一层。
% 支持当前 GN / L-BFGS-B 整体迭代及其 Halpern 加速的三阶合成张量实验。
% 输出 KKT/gap 的时间性能图、终点质量分布、配对汇总表；不自动选择方法。
% 本文件位于计算源码签名范围之外，编辑配置不会改变已有实验的源码签名。
%
% 用法：
%   1. 修改本配置区。
%   2. run('run_experiment.m')，或者在编辑器中直接点击 Run。
%   3. 单组结果路径为 outdir，多组结果路径为 outdirs；配置为 cfg / cfgs。
% 旧 AHALS/HER 交替实验及单独的 median 实验仍使用各自入口。

%% ======================== 用户配置区开始 ========================
settings = struct();

% A. 执行方式
settings.action = 'new';               % 'new' / 'resume' / 'analyze' / 'plan'
settings.existing_dir = '';            % resume/analyze：含 manifest.mat 的结果目录
settings.run_name = 'my_experiment';    % 新实验短名称：英文、数字、下划线或连字符
settings.output_root = '';             % 留空：仓库/allatonce/results
settings.new_output_dir = '';          % 留空：自动生成新目录；非空时必须尚不存在
% resume/analyze 使用保存的配置，不采用 B--F 中的新实验参数。
% plan 只校验并打印配置，不生成数据、不启动求解器、不编译。

% B. 张量与观测噪声
settings.dims = [200, 200, 200];        % 三个维度，均 >= rank；第三维 >= 2
settings.rank = 5;
settings.factor_type = 'dense';        % 'dense' 或 'sparse'
settings.collinearity_mode = 'pairwise'; % 'pairwise'：每对列的余弦；'mean'：旧平均余弦
settings.collinearity = 0.95;          % pairwise 要求 0 <= c < 1；mean 保留旧构造
% 可写成 [0.2, 0.5, 0.8, 0.95]：按列表分别运行，分别保存，不合并 tau 图。
settings.zero_fraction = 0.8;          % 仅 sparse：因子元素置零的概率，0 <= p < 1
% sparse 或 rank=1 时不控制列共线性；其配置中 c=NaN 表示“不适用”。
settings.noise_levels = [0, 0];        % [加性阶段参数, 乘性阶段参数]；各自 0 <= ell < 100
settings.noise_distribution = 'half-normal'; % 'half-normal' 或 'gaussian'
% [0,0] 为无观测噪声；[3,3] 是两个阶段的参数，不表示总噪声恰好为 3%。
% 每阶段使用 sqrt(ell/(100-ell)) 缩放；实际噪声比例保存于 generation.relative_noise。
settings.xi = 1e-30;                   % 目标函数的 ridge 正则化系数，不是观测噪声
settings.normalize_data = false;      % true 会同时缩放数据与真实因子

% C. 配对实验规模与共同停机规则
settings.datasets = 1;                 % 独立 instance 数量；正式实验可改为 10
settings.starts = 3;                   % 每个 instance 的共享初值数量，1--999；可改为 10
settings.seed = 35512;
settings.max_iters = 1000;
settings.max_time = 60;                % 每个方法/instance/初值的秒数预算，须有限且 > 0
settings.kkt_tolerance = 1e-6;         % 所有方法在每个实际迭代点检查相同的正则化 KKT
settings.halpern_safeguard = false;    % true：启用 sliding-window 周期检查；false：直接接受加速点
settings.check_interval = 5;          % q：每 q 个外层迭代点检查一次；q=1 即每步检查
settings.window_reference = 'certified_pg'; % 参考步进展证书；'native' 保留旧实验策略但没有新增的KKT保证
% 窗口检查决定是否接受加速；KKT 停机检查始终每步执行。
% certified_pg：首次基础更新满足最低下降量时直接复用；否则用带回溯的全变量投影梯度参考步。
% 窗口检查失败时采用该参考点。证书的梯度复用检查点已经计算的 KKT 梯度。
% 原生 GN 信赖域 / L-BFGS-B 线搜索仍属于基础更新 T。

% D. 方法选择
settings.method_mode = 'grid';         % 'grid' 自动组合；'custom' 手写完整方法名
settings.base_methods = {'GN', 'L-BFGS-B'}; % 也可只写 {'GN'} 或 {'L-BFGS-B'}
settings.steps = {'HA', 'HFA', 'HFB'};   % 留空 {} 则仅跑基线；也支持显式加入 'HC'
settings.modifications = {'N', 'E', 'R'};
settings.projections = {'BF', 'AF'};
% 默认 2*(1+3*3*2)=38 种。HC 若选入，每个基础方法只保留一个代表。
settings.custom_methods = { ...
    'GN', 'GN-HFB-N-BF', ...
    'L-BFGS-B', 'L-BFGS-B-HFB-R-BF'};
% 仅 method_mode='custom' 时采用上面列表；自动补入对应基线，并打印实际列表。

% E. 分析指标（不作为新的在线停机条件）
settings.gap_fraction = 1e-4;           % 相对本批最佳观测 data-fit 的 gap 阈值
settings.recovery_threshold = 1e-8;     % 无噪声相对重构误差阈值

% F. 原生求解器参数（一般保持默认；不是 AHALS 内层设置）
settings.lbfgs_memory = 10;
settings.cg_max_iters = 15;
settings.cg_tol = 1e-6;
settings.max_total_iters = [];         % [] -> 100*(max_iters+1)，L-BFGS-B 通信调用上限
settings.gn_delta = [];                % [] 使用 GN 默认初始信赖域半径

% G. 可选输入复用与环境路径
settings.source_class_dir = '';        % 默认生成新数据；仅可填参数匹配、已完成的旧批次
% 改尺寸/秩/共线性值或定义/噪声时应留空，避免复用原设置的张量。
% 这里接受已有 all-at-once 批次，不接受旧式独立 Y.mat/initialset.mat 目录。
settings.tensorlab_root = '';          % 留空：复用当前路径或查找仓库中的 Tensorlab
settings.lbfgsb_root = '';             % 留空：复用已编译 hook 对应的安装/build 记录
% 若切换 L-BFGS-B 源码安装，需要先用 r4a_build_lbfgsb(新路径) 重建 hook。
settings.run_checks = false;           % true：所选引擎的小型检查；启用窗口时也检查原生窗口分支
% 本入口复用现有 MEX，不自动重新编译。首次安装请先完成原来的 prepare/check。
%% ======================== 用户配置区结束 ========================

experiment_root = fileparts(mfilename('fullpath'));
assert(isfile(fullfile(experiment_root,'allatonce','r4a_setup.m')), ...
    'R4U:Location','Keep run_experiment.m in the repository root.');
addpath(fullfile(experiment_root,'revision'),'-begin');
addpath(fullfile(experiment_root,'allatonce'),'-begin');
r4a_setup();
action = lower(u_text(settings.action,'action',false));
assert(any(strcmp(action,{'new','resume','analyze','plan'})), ...
    'R4U:Action','action must be new, resume, analyze, or plan.');
settings.run_checks = u_flag(settings.run_checks,'run_checks');

if any(strcmp(action,{'resume','analyze'}))
    outdir = u_path(settings.existing_dir,experiment_root,'existing_dir',false);
    manifest = fullfile(outdir,'manifest.mat');
    assert(isfile(manifest),'R4U:Manifest','No manifest.mat in %s.',outdir);
    saved = load(manifest,'cfg');
    assert(isfield(saved,'cfg') && isstruct(saved.cfg) && isscalar(saved.cfg), ...
        'R4U:Manifest','The selected manifest must contain a configuration struct.');
    cfg = saved.cfg;
    cfg.output_dir = outdir;
    outdirs = {outdir}; cfgs = {cfg};
    fprintf('%s: using the saved manifest configuration. New-experiment fields are ignored.\n',action);
    fprintf('Result directory: %s\n',outdir);
    if strcmp(action,'analyze')
        analysis = r4a_analyze(outdir);
    else
        cfg.resume = true; cfgs = {cfg};
        u_print(cfg,1,1);
        selected_bases = u_bases(cfg.methods);
        u_solver_paths(settings,selected_bases,experiment_root);
        if settings.run_checks
            checks = r4a_check(selected_bases); assert(checks.passed);
            if cfg.halpern_safeguard
                checks.periodic_window = r4a_check_window(selected_bases);
                assert(checks.periodic_window.passed);
            end
        end
        outdir = r4a_run_class1(cfg);
    end
    return;
end

cfgs = u_configurations(settings,experiment_root);
outdirs = cellfun(@(item)item.output_dir,cfgs,'UniformOutput',false);
total_runs = 0; nominal_seconds = 0;
for experiment_index = 1:numel(cfgs)
    cfg = cfgs{experiment_index};
    u_print(cfg,experiment_index,numel(cfgs));
    count = cfg.datasets*cfg.starts*numel(cfg.methods);
    total_runs = total_runs+count;
    nominal_seconds = nominal_seconds+count*cfg.max_time;
end
fprintf('\nTotal: %d solver runs; sum of nominal time caps %.2f hours (not a runtime prediction).\n', ...
    total_runs,nominal_seconds/3600);
if strcmp(action,'plan')
    outdir = outdirs{1};
    fprintf('Plan only: no tensors, solver runs, output folders or native builds were created.\n');
    return;
end

selected_bases = u_bases(cfgs{1}.methods);
u_solver_paths(settings,selected_bases,experiment_root);
if settings.run_checks
    checks = r4a_check(selected_bases); assert(checks.passed);
    if cfgs{1}.halpern_safeguard
        checks.periodic_window = r4a_check_window(selected_bases);
        assert(checks.periodic_window.passed);
    end
end
% Existing dependency checks verify only the selected engines; no MEX build.
r4a_dependencies(cfgs{1}.methods,true);
for experiment_index = 1:numel(cfgs)
    cfg = cfgs{experiment_index};
    fprintf('\nRunning experiment %d/%d into %s\n',experiment_index,numel(cfgs),cfg.output_dir);
    outdir = r4a_run_class1(cfg);
    outdirs{experiment_index} = outdir;
    u_generation_summary(outdir,cfg);
end
fprintf('\nFinished. Result directories are available in outdirs:\n');
disp(outdirs(:));

function cfgs = u_configurations(s,root)
% Validate the full batch before the first solver starts.
validateattributes(s.dims,{'numeric'},{'real','finite','vector','numel',3,'integer','positive'},mfilename,'dims');
validateattributes(s.rank,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,'rank');
assert(all(s.dims>=s.rank),'R4U:Rank','Each dimension must be at least rank.');
assert(s.dims(3)>=2,'R4U:Dimensions', ...
    'The current three-way runner requires dims(3)>=2; MATLAB drops a trailing singleton dimension.');
validateattributes(s.datasets,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,'datasets');
validateattributes(s.starts,{'numeric'},{'real','finite','scalar','integer','positive','<=',999},mfilename,'starts');
% The existing seed spacing is 1000 per instance. Keep initial streams from
% overlapping the next instance's generation stream.
validateattributes(s.seed,{'numeric'},{'real','finite','scalar','integer','nonnegative'},mfilename,'seed');
assert(double(s.seed)+100000+1000*double(s.datasets)+double(s.starts)+50000000<=double(intmax('uint32')), ...
    'R4U:Seed','Derived data/start/order seeds exceed the MATLAB uint32 RNG range.');
validateattributes(s.xi,{'numeric'},{'real','finite','scalar','nonnegative'},mfilename,'xi');
validateattributes(s.max_time,{'numeric'},{'real','finite','scalar','positive'},mfilename,'max_time');
validateattributes(s.kkt_tolerance,{'numeric'},{'real','finite','scalar','positive'},mfilename,'kkt_tolerance');
s.halpern_safeguard=u_flag(s.halpern_safeguard,'halpern_safeguard');
validateattributes(s.check_interval,{'numeric'}, ...
    {'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,'check_interval');
validateattributes(s.gap_fraction,{'numeric'},{'real','finite','scalar','>',0,'<',1},mfilename,'gap_fraction');
validateattributes(s.recovery_threshold,{'numeric'},{'real','finite','scalar','positive'},mfilename,'recovery_threshold');
validateattributes(s.noise_levels,{'numeric'},{'real','finite','vector','numel',2,'>=',0,'<',100},mfilename,'noise_levels');
validateattributes(s.zero_fraction,{'numeric'},{'real','finite','scalar','>=',0,'<',1},mfilename,'zero_fraction');
native_integer_fields={'max_iters','lbfgs_memory','cg_max_iters'};
for j=1:numel(native_integer_fields)
    name=native_integer_fields{j};
    validateattributes(s.(name),{'numeric'},{'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,name);
    s.(name)=double(s.(name));
end
if ~isempty(s.max_total_iters)
    validateattributes(s.max_total_iters,{'numeric'},{'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,'max_total_iters');
    s.max_total_iters=double(s.max_total_iters);
end
validateattributes(s.cg_tol,{'numeric'},{'real','finite','scalar','>',0,'<',1},mfilename,'cg_tol');
s.cg_tol=double(s.cg_tol);
kind = lower(u_text(s.factor_type,'factor_type',false));
assert(any(strcmp(kind,{'dense','sparse'})),'R4U:FactorType','factor_type must be dense or sparse.');
distribution = lower(u_text(s.noise_distribution,'noise_distribution',false));
assert(any(strcmp(distribution,{'half-normal','gaussian'})), ...
    'R4U:Noise','noise_distribution must be half-normal or gaussian.');
normalize = u_flag(s.normalize_data,'normalize_data');
label = u_text(s.run_name,'run_name',false);
assert(~isempty(regexp(label,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'R4U:RunName','run_name must use letters, digits, underscores or hyphens and start with a letter/digit.');
if strcmp(kind,'dense') && s.rank>1
    validateattributes(s.collinearity,{'numeric'},{'real','finite','vector','nonempty','>=',0,'<=',1},mfilename,'collinearity');
    values = reshape(s.collinearity,1,[]);
    assert(numel(unique(values))==numel(values),'R4U:Cosine','Remove duplicate collinearity values.');
else
    assert(isempty(s.collinearity) || isscalar(s.collinearity), ...
        'R4U:Cosine','Sparse/rank-one factors do not have a controlled collinearity sweep.');
    values = NaN;
    fprintf('Column-cosine target is not applicable for %s rank-%d factors; c=NaN denotes N/A.\n',kind,s.rank);
end
requested_mode=lower(u_text(s.collinearity_mode,'collinearity_mode',false));
assert(any(strcmp(requested_mode,{'mean','pairwise'})),'R4U:CosineMode', ...
    'collinearity_mode must be pairwise or mean.');
mode_spec=struct('kind',kind,'rank',double(s.rank),'collinearity_mode',requested_mode);
collinearity_mode=r4_collinearity_mode(mode_spec);
if strcmp(collinearity_mode,'pairwise')
    assert(all(values<1),'R4U:Cosine', ...
        'Pairwise cosine must be below 1 to keep distinct factor columns.');
end
output_root = u_path(s.output_root,root,'output_root',true);
if isempty(output_root), output_root=fullfile(root,'allatonce','results'); end
explicit_output = u_path(s.new_output_dir,root,'new_output_dir',true);
source_dir = u_path(s.source_class_dir,root,'source_class_dir',true);
assert(numel(values)==1 || (isempty(explicit_output) && isempty(source_dir)), ...
    'R4U:Sweep','For a collinearity list, leave new_output_dir and source_class_dir empty.');
if ~isempty(source_dir)
    assert(isfile(fullfile(source_dir,'manifest.mat')),'R4U:InputSource', ...
        'source_class_dir must contain a compatible manifest and completed runs.');
end
methods = u_methods(s);
cfgs = cell(1,numel(values));
stamp = datestr(now,'yyyymmdd_HHMMSS');
for k=1:numel(values)
    cfg = r4a_class1_config('pilot');
    cfg.cases.dims = double(reshape(s.dims,1,[]));
    cfg.cases.rank = double(s.rank);
    cfg.cases.kind = kind;
    cfg.cases.collinearity = values(k);
    cfg.cases.collinearity_mode = collinearity_mode;
    cfg.cases.zero_fraction = double(s.zero_fraction);
    cfg.cases.noise_levels = double(reshape(s.noise_levels,1,[]));
    cfg.cases.noise_distribution = distribution;
    case_tag = kind;
    if isfinite(values(k))
        case_tag=[kind,'_',collinearity_mode,'_c',strrep(sprintf('%.6g',values(k)),'.','p')];
    end
    cfg.cases.name = [label,'_',case_tag];
    cfg.experiment = 'whole_variable_halpern_manual_v1';
    reference_mode=lower(u_text(s.window_reference,'window_reference',false));
    assert(any(strcmp(reference_mode,{'certified_pg','native'})), ...
        'R4U:WindowReference','window_reference must be certified_pg or native.');
    protocol='unchecked';
    if s.halpern_safeguard
        protocol=sprintf('window_q%d_%s',s.check_interval,reference_mode);
    end
    cfg.suite = [cfg.cases.name,'_',protocol];
    cfg.datasets = double(s.datasets); cfg.starts = double(s.starts); cfg.seed = double(s.seed);
    cfg.xi = double(s.xi); cfg.normalize_data = normalize;
    cfg.max_iters = s.max_iters; cfg.max_time = double(s.max_time);
    cfg.stop_tolerance = double(s.kkt_tolerance); cfg.kkt_target = cfg.stop_tolerance;
    cfg.gap_fraction = double(s.gap_fraction); cfg.recovery_threshold = double(s.recovery_threshold);
    cfg.lbfgs_memory = s.lbfgs_memory; cfg.cg_max_iters = s.cg_max_iters; cfg.cg_tol = s.cg_tol;
    if ~isempty(s.max_total_iters), cfg.max_total_iters=s.max_total_iters; end
    if ~isempty(s.gn_delta)
        validateattributes(s.gn_delta,{'numeric'},{'real','finite','scalar','positive'},mfilename,'gn_delta');
        cfg.gn_delta=double(s.gn_delta);
    end
    cfg.methods = methods;
    cfg.source_class_dir = source_dir;
    cfg.halpern_safeguard = s.halpern_safeguard;
    cfg.check_interval = double(s.check_interval);
    cfg.window_reference = reference_mode;
    cfg.trace = true; cfg.store_trace_factors = false; cfg.resume = true;
    cfg = r4a_options(cfg);
    if isempty(explicit_output)
        prefix=fullfile(output_root,sprintf('%s_%02d_%s',cfg.suite,k,stamp));
        destination=prefix; suffix=0;
        while exist(destination,'file')~=0
            suffix=suffix+1; destination=sprintf('%s_%02d',prefix,suffix);
        end
    else
        destination=explicit_output;
        assert(exist(destination,'file')==0,'R4U:OutputExists', ...
            'New output directory already exists: %s. Use action=resume to continue it.',destination);
    end
    cfg.output_dir=destination; cfgs{k}=cfg;
end
end

function methods = u_methods(s)
mode=lower(u_text(s.method_mode,'method_mode',false));
requested={};
switch mode
    case 'grid'
        bases=u_list(s.base_methods,'base_methods',false);
        steps=u_list(s.steps,'steps',true);
        modifications=u_list(s.modifications,'modifications',true);
        histories=u_list(s.projections,'projections',true);
        assert(all(ismember(bases,{'GN','L-BFGS-B'})),'R4U:Methods','Select GN and/or L-BFGS-B.');
        assert(all(ismember(steps,{'HA','HFA','HFB','HC'})),'R4U:Methods','steps must use HA, HFA, HFB, HC.');
        assert(all(ismember(modifications,{'N','E','R'})) && all(ismember(histories,{'BF','AF'})), ...
            'R4U:Methods','Use N/E/R and BF/AF.');
        if any(~strcmp(steps,'HC'))
            assert(~isempty(modifications) && ~isempty(histories), ...
                'R4U:Methods','Dynamic steps require at least one modification and projection setting.');
        end
        for b=1:numel(bases)
            requested{end+1}=bases{b}; %#ok<AGROW>
            for h=1:numel(steps)
                if strcmp(steps{h},'HC')
                    requested{end+1}=[bases{b},'-HC-N-BF']; %#ok<AGROW>
                else
                    for m=1:numel(modifications)
                        for p=1:numel(histories)
                            requested{end+1}=strjoin({bases{b},steps{h},modifications{m},histories{p}},'-'); %#ok<AGROW>
                        end
                    end
                end
            end
        end
    case 'custom'
        requested=u_list(s.custom_methods,'custom_methods',false);
    otherwise
        error('R4U:Methods','method_mode must be grid or custom.');
end
methods={};
for k=1:numel(requested)
    spec=r4a_method_spec(requested{k});
    if ~any(strcmp(spec.id,methods)), methods{end+1}=spec.id; end %#ok<AGROW>
end
bases=u_bases(methods);
missing=bases(~ismember(bases,methods));
if ~isempty(missing)
    fprintf('Adding required unaccelerated controls: %s\n',strjoin(missing,', '));
    methods=[missing,methods];
end
end

function bases = u_bases(methods)
methods=u_list(methods,'methods',false); bases={};
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    if ~any(strcmp(spec.base_method,bases)), bases{end+1}=spec.base_method; end %#ok<AGROW>
end
end

function u_print(cfg,index,total)
fprintf('\n[%d/%d] %s\n',index,total,cfg.cases.name);
fprintf('Factors=%s; dimensions=[%d %d %d]; rank=%d.\n', ...
    cfg.cases.kind,cfg.cases.dims,cfg.cases.rank);
if strcmp(cfg.cases.kind,'sparse')
    fprintf('Zero probability=%g; column cosine is not controlled.\n',cfg.cases.zero_fraction);
elseif cfg.cases.rank>1
    fprintf('Target %s column cosine=%.6g; dense-factor zero probability is not used.\n', ...
        r4_collinearity_mode(cfg.cases),cfg.cases.collinearity);
else
    fprintf('Rank one: column cosine is not applicable.\n');
end
fprintf('Observation noise=[%g %g] (%s); ridge xi=%g; normalize=%d; seed=%d.\n', ...
    cfg.cases.noise_levels,cfg.cases.noise_distribution,cfg.xi,cfg.normalize_data,cfg.seed);
fprintf('%d instances x %d shared starts x %d methods = %d solver runs.\n', ...
    cfg.datasets,cfg.starts,numel(cfg.methods),cfg.datasets*cfg.starts*numel(cfg.methods));
fprintf('Per run: max_iters=%d; max_time=%g s; KKT=%g at every actual point.\n', ...
    cfg.max_iters,cfg.max_time,cfg.stop_tolerance);
if cfg.halpern_safeguard
    reference_mode='native';
    if isfield(cfg,'window_reference'), reference_mode=cfg.window_reference; end
    fprintf('Halpern acceptance: periodic window q=%d; reference=%s.\n', ...
        cfg.check_interval,reference_mode);
else
    fprintf('Halpern acceptance: always (unchecked).\n');
end
fprintf('One dense observation tensor alone occupies approximately %.3f GiB.\n',prod(cfg.cases.dims)*8/1024^3);
fprintf('Methods: %s\n',strjoin(cfg.methods,', '));
fprintf('Output: %s\n',cfg.output_dir);
if ~isempty(cfg.source_class_dir), fprintf('Import compatible inputs from: %s\n',cfg.source_class_dir); end
end

function u_solver_paths(s,bases,root)
% Set up only the requested engines. Never compile from this launcher.
if any(strcmp(bases,'GN'))
    folder=u_package(s.tensorlab_root,'tensorlab',root);
    assert(~isempty(folder),'R4U:Tensorlab', ...
        'Set settings.tensorlab_root to the folder containing nlsb_gndl.m.');
    addpath(genpath(folder),'-begin');
end
if any(strcmp(bases,'L-BFGS-B'))
    folder=u_package(s.lbfgsb_root,'lbfgsb',root);
    if ~isempty(folder)
        metadata=fullfile(root,'allatonce','generated','r4a_lbfgsb_build.mat');
        if isfile(metadata)
            record=load(metadata,'build_info');
            if isfield(record,'build_info') && isfield(record.build_info,'source_root')
                [a,selected]=fileattrib(folder);
                [b,compiled]=fileattrib(record.build_info.source_root);
                same=a && b;
                if same
                    if ispc, same=strcmpi(selected.Name,compiled.Name);
                    else, same=strcmp(selected.Name,compiled.Name); end
                end
                assert(same,'R4U:LBFGSBInstallation', ...
                    ['The selected L-BFGS-B root differs from the existing hook build. ', ...
                     'Run r4a_build_lbfgsb with the selected source root before switching installations.']);
            end
        end
        addpath(fullfile(folder,'Matlab'),'-begin');
    end
end
r4a_setup();
end

function folder = u_package(requested,kind,root)
requested=u_path(requested,root,[kind,'_root'],true);
if ~isempty(requested)
    assert(u_package_valid(requested,kind),'R4U:Package','Invalid %s package directory: %s.',kind,requested);
    folder=requested; return;
end
candidates={};
if strcmp(kind,'tensorlab')
    current=which('nlsb_gndl');
    if ~isempty(current), candidates{end+1}=fileparts(current); end
    patterns={'tensorlab*','Tensorlab*','TensorLab*'};
else
    metadata=fullfile(root,'allatonce','generated','r4a_lbfgsb_build.mat');
    if isfile(metadata)
        loaded=load(metadata,'build_info');
        if isfield(loaded,'build_info') && isfield(loaded.build_info,'source_root')
            candidates{end+1}=loaded.build_info.source_root;
        end
    end
    current=which('lbfgsb_wrapper');
    if ~isempty(current), candidates{end+1}=fileparts(fileparts(current)); end
    patterns={'L-BFGS-B-C*','lbfgsb*'};
end
% A previously selected valid installation has priority.
for k=1:numel(candidates)
    if u_package_valid(candidates{k},kind), folder=candidates{k}; return; end
end
candidates={}; locations={root,fullfile(root,'external'),fullfile(root,'toolboxes'),fileparts(root)};
for j=1:numel(locations)
    for p=1:numel(patterns)
        entries=dir(fullfile(locations{j},patterns{p}));
        for k=1:numel(entries)
            candidate=fullfile(entries(k).folder,entries(k).name);
            if entries(k).isdir && u_package_valid(candidate,kind)
                candidates{end+1}=candidate; %#ok<AGROW>
            end
        end
    end
end
if ispc
    [~,keep]=unique(lower(string(candidates)),'stable'); candidates=candidates(keep);
else
    candidates=unique(candidates,'stable');
end
assert(numel(candidates)<=1,'R4U:Packages', ...
    'Multiple %s installations found; set the corresponding settings path explicitly.',kind);
folder=''; if ~isempty(candidates), folder=candidates{1}; end
end

function yes = u_package_valid(folder,kind)
yes=false; if isempty(folder) || ~isfolder(folder), return; end
if strcmp(kind,'tensorlab')
    names={'nlsb_gndl.m','cpdgen.m','mtkrprod.m','mpcg.m'};
    yes=all(cellfun(@(name)isfile(fullfile(folder,name)),names));
else
    yes=isfolder(fullfile(folder,'Matlab')) && isfile(fullfile(folder,'src','lbfgsb.c'));
end
end

function u_generation_summary(outdir,cfg)
data=load(fullfile(outdir,'instances','c01_d001.mat'),'generation');
g=data.generation;
fprintf('First instance: actual relative observation noise=%g; zero fractions=%s.\n', ...
    g.relative_noise,mat2str(g.zero_fraction,4));
disp(array2table(g.collinearity,'VariableNames',{'MeanCosine','MinCosine','MaxCosine'}, ...
    'RowNames',{'Mode1','Mode2','Mode3'}));
if strcmp(cfg.cases.kind,'dense') && cfg.cases.rank>1
    mode=r4_collinearity_mode(cfg.cases);
    if strcmp(mode,'pairwise')
        error_per_mode=max(abs(g.collinearity(:,2:3)-cfg.cases.collinearity),[],2);
        assert(all(error_per_mode<1e-10), ...
            'R4U:GeneratedCosine','A stored factor column pair misses the prescribed cosine.');
    else
        assert(all(abs(g.collinearity(:,1)-cfg.cases.collinearity)<1e-3), ...
            'R4U:GeneratedCosine','The stored mean column cosine target is inconsistent.');
    end
end
end

function values = u_list(value,name,allow_empty)
if ischar(value) || isstring(value), value=cellstr(value); end
assert(iscell(value) && (isvector(value) || isempty(value)), ...
    'R4U:List','%s must be a cell/string list.',name);
assert(allow_empty || ~isempty(value),'R4U:List','%s must not be empty.',name);
values=cell(1,numel(value));
for k=1:numel(value), values{k}=upper(strtrim(u_text(value{k},name,false))); end
end

function text = u_text(value,name,allow_empty)
if isstring(value) && isscalar(value), value=char(value); end
assert(ischar(value) && (isrow(value) || isempty(value)), ...
    'R4U:Text','%s must be a character row or scalar string.',name);
text=strtrim(value);
assert(allow_empty || ~isempty(text),'R4U:Text','%s must not be empty.',name);
end

function value = u_flag(value,name)
assert(isscalar(value) && (islogical(value) || ...
    (isnumeric(value) && isreal(value) && isfinite(value) && any(value==[0,1]))), ...
    'R4U:Logical','%s must be true or false.',name);
value=logical(value);
end

function value = u_path(value,root,name,allow_empty)
value=u_text(value,name,allow_empty);
if isempty(value), return; end
absolute=startsWith(value,'/') || startsWith(value,'\') || ...
    ~isempty(regexp(value,'^[A-Za-z]:[\\/]','once'));
if ~absolute, value=fullfile(root,value); end
end
