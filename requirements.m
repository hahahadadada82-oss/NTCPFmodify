%% REQUIREMENTS: 每次打开 MATLAB 后，在仓库根目录运行 requirements 即可。
% 自动恢复项目/工具包路径、MinGW 环境，以及整体迭代实验的专用接口。
% 缺失的 MEX 自动编译；有效的现有 MEX 直接复用，不必再手动 mex -setup。
% 本文件与 run_experiment.m 同层。也可 run(fullfile(repo,'requirements.m'))。
% 本脚本不启动实验，也不重复运行求解器测试。
%
% 用户配置：D:\mingw81 是编译器根目录，应包含 bin\gcc.exe。
% 如果实际为 D:\mingw81\mingw64\bin\gcc.exe，会自动识别这一层。
% 两个工具包留空时优先查找当前仓库，再查找已有路径和常用依赖目录。
% 已有非空工作区变量会沿用；重启 MATLAB 后使用下面的默认值。
if ~exist('mingw_root','var') || isempty(mingw_root)
    mingw_root = 'D:\mingw81';
end
if ~exist('lbfgsb_root','var') || isempty(lbfgsb_root)
    lbfgsb_root = '';       % 例如 fullfile(repo,'L-BFGS-B-C-master')
end
if ~exist('tensorlab_root','var') || isempty(tensorlab_root)
    tensorlab_root = '';    % 例如 fullfile(repo,'tensorlab')
end
%
% Standard MEX: L-BFGS-B-C-master/Matlab/lbfgsb_wrapper.<mexext>
% Whole-variable MEX + record: allatonce/generated/r4a_lbfgsb_mex.<mexext>
%                              allatonce/generated/r4a_lbfgsb_build.mat
% MW_MINGW64_LOC and PATH are changed only in this MATLAB process.
% No download, Add-On installation, setx, restoredefaultpath or savepath.
% Official manual MinGW setup guidance:
% https://www.mathworks.com/matlabcentral/answers/313298

requirements_root = fileparts(mfilename('fullpath'));
assert(exist(fullfile(requirements_root,'revision','r4_setup.m'),'file')==2, ...
    'R4:RequirementsLocation','Keep requirements.m in the NTCPFmodify repository root.');
assert(isfile(fullfile(requirements_root,'allatonce','r4a_setup.m')), ...
    'R4:RequirementsLocation','The current checkout must include the allatonce folder.');

% Restore the compiler's SESSION environment BEFORE querying MEX detection.
requirements_mingw_root = '';
if ispc
    requirements_mingw_root = requirements_restore_mingw(mingw_root);
    mingw_root = requirements_mingw_root;
end
requirements_compiler_ready = false;

addpath(fullfile(requirements_root,'revision'),'-begin');
r4_setup();
addpath(fullfile(requirements_root,'allatonce'),'-begin');
r4a_setup();

lbfgsb_root = requirements_find_package(lbfgsb_root,'lbfgsb',requirements_root);
tensorlab_root = requirements_find_package(tensorlab_root,'tensorlab',requirements_root);
requirements_lbfgsb_matlab = fullfile(lbfgsb_root,'Matlab');
addpath(requirements_lbfgsb_matlab,'-begin');
addpath(genpath(tensorlab_root),'-begin');
r4a_setup();
rehash;

%% 标准 L-BFGS-B 接口：存在时复用，缺失时编译一次。
requirements_binary = fullfile(requirements_lbfgsb_matlab, ...
    ['lbfgsb_wrapper.',mexext]);
if exist(requirements_binary,'file')~=3
    requirements_select_compiler(requirements_mingw_root);
    requirements_compiler_ready = true;
    fprintf('Building missing standard L-BFGS-B-C MEX.\n');
    requirements_binary = r4_build_lbfgsb(lbfgsb_root);
else
    fprintf('Reusing existing L-BFGS-B-C MEX: %s\n',requirements_binary);
end
rehash;
assert(exist('lbfgsb_wrapper','file')==3, ...
    'R4:MexNotResolved','MATLAB must resolve lbfgsb_wrapper as a MEX (exist == 3).');
assert(requirements_same_folder(fileparts(which('lbfgsb_wrapper')), ...
    requirements_lbfgsb_matlab), ...
    'R4:MixedLbfgsb','lbfgsb_wrapper must resolve from the selected lbfgsb_root/Matlab.');

requirements_tensorlab_functions = {'nlsb_gndl','cpdgen','mtkrprod','mpcg'};
for requirements_i = 1:numel(requirements_tensorlab_functions)
    requirements_name = requirements_tensorlab_functions{requirements_i};
    requirements_resolved = which(requirements_name);
    assert(~isempty(requirements_resolved) && ...
        requirements_same_folder(fileparts(requirements_resolved),tensorlab_root), ...
        'R4:MixedTensorlab', ...
        ['%s must resolve from the selected tensorlab_root. Check for another ', ...
         'Tensorlab installation or a shadowing function on the MATLAB path.'], ...
        requirements_name);
end

%% GN 接口：按需恢复生成的 MATLAB 文件，不需要 C 编译。
requirements_gn = r4a_dependencies({'GN'},true);

%% 整体迭代 L-BFGS-B：缺文件、缺记录或接口失效时才重建。
requirements_generated = fullfile(requirements_root,'allatonce','generated');
requirements_rebuild_reason = requirements_hook_status( ...
    requirements_generated,lbfgsb_root);
if ~isempty(requirements_rebuild_reason)
    fprintf('Preparing whole-variable L-BFGS-B hook: %s\n',requirements_rebuild_reason);
    if ~requirements_compiler_ready
        requirements_select_compiler(requirements_mingw_root);
        requirements_compiler_ready = true;
    end
    r4a_build_lbfgsb(lbfgsb_root);
else
    fprintf('Reusing whole-variable L-BFGS-B MEX: %s\n',which('r4a_lbfgsb_mex'));
end
r4a_setup();
rehash;
assert(exist('r4a_lbfgsb_mex','file')==3 && ...
    requirements_same_folder(fileparts(which('r4a_lbfgsb_mex')),requirements_generated), ...
    'R4:WholeVariableMex','The whole-variable MEX must resolve from this checkout''s allatonce/generated.');

%% 最终检查：原交替实验和当前整体迭代实验分别报告。
requirements_methods = r4_method_ids();
requirements_report = r4_dependencies(requirements_methods,true);
requirements_allatonce_methods = r4a_method_ids();
requirements_allatonce_report = r4a_dependencies(requirements_allatonce_methods,true);
assert(requirements_allatonce_report.all_available);

fprintf('\nMATLAB: %s\nPlatform: %s\nProject: %s\n',version,computer,requirements_root);
if ispc, fprintf('MinGW root: %s\n',requirements_mingw_root); end
fprintf('L-BFGS-B-C root: %s\nTensorlab root: %s\n',lbfgsb_root,tensorlab_root);
fprintf('\nResolved project and solver entry points:\n');
requirements_show = {'r4_setup','r4a_setup','run_experiment', ...
    'lbfgsb_wrapper','r4a_lbfgsb_mex','nlsb_gndl','cpdgen','mtkrprod','mpcg'};
for requirements_i = 1:numel(requirements_show)
    requirements_name = requirements_show{requirements_i};
    requirements_resolved = which(requirements_name);
    if isempty(requirements_resolved)
        requirements_resolved = '(not on path; root scripts are run from the checkout)';
    end
    fprintf('  %-20s %s\n',requirements_name,requirements_resolved);
end

fprintf('\nAlternating experiment: %d method dependencies ready.\n',numel(requirements_methods));
fprintf('Whole-variable experiment: %d configuration dependencies ready.\n',numel(requirements_allatonce_methods));
fprintf(['环境配置完成。两个 L-BFGS-B 接口和 GN 接口均已就绪。\n', ...
    '以后重启 MATLAB 后，在仓库根目录运行 requirements 即可。\n', ...
    '修改 run_experiment.m 中的配置后运行：\n', ...
    '  run(fullfile(requirements_root,''run_experiment.m''));\n']);

function compiler_root = requirements_restore_mingw(requested)
% MathWorks detects a manual MinGW installation through MW_MINGW64_LOC.
if isstring(requested), requested=char(requested); end
assert(ischar(requested) && isrow(requested) && ~isempty(requested), ...
    'R4:MinGWPath','Set mingw_root to the compiler folder, for example D:/mingw81.');
candidates={requested,fullfile(requested,'mingw64')};
[~,leaf]=fileparts(requested);
if strcmpi(leaf,'bin'), candidates{end+1}=fileparts(requested); end
compiler_root='';
for k=1:numel(candidates)
    if isfile(fullfile(candidates{k},'bin','gcc.exe'))
        compiler_root=requirements_absolute_folder(candidates{k});
        break;
    end
end
assert(~isempty(compiler_root),'R4:MinGWPath', ...
    ['No bin/gcc.exe found under %s or its mingw64 subfolder. ', ...
     'Set mingw_root at the top of requirements.m to the installed compiler root.'],requested);
setenv('MW_MINGW64_LOC',compiler_root);
compiler_bin=fullfile(compiler_root,'bin');
entries=strsplit(getenv('PATH'),pathsep,'CollapseDelimiters',false);
comparison=regexprep(strrep(strtrim(entries),'"',''),'[\\/]+$','');
entries=entries(~strcmpi(comparison,compiler_bin));
setenv('PATH',strjoin([{compiler_bin},entries],pathsep));
fprintf('Restored MinGW session environment: %s\n',compiler_root);
end

function requirements_select_compiler(compiler_root)
% Select once, only when compilation is actually needed. No manual prompt.
if ispc
    assert(~isempty(compiler_root) && isfile(fullfile(compiler_root,'bin','gcc.exe')), ...
        'R4:MinGWPath','The configured MinGW root does not contain bin/gcc.exe.');
    xml=fullfile(matlabroot,'bin','win64','mexopts','mingw64.xml');
    if ~isfile(xml)
        available=mex.getCompilerConfigurations('C','Installed');
        xml='';
        for k=1:numel(available)
            if strcmpi(available(k).Language,'C') && ...
                    contains(lower(available(k).Name),'mingw') && ...
                    isfile(available(k).MexOpt)
                xml=available(k).MexOpt; break;
            end
        end
    end
    assert(~isempty(xml),'R4:MinGWConfiguration', ...
        'MATLAB has no MinGW C options file. MATLAB=%s; MW_MINGW64_LOC=%s.', ...
        version,compiler_root);
    try
        mex(['-setup:',char(xml)],'C');
    catch cause
        failure=MException('R4:MinGWConfiguration', ...
            ['Could not configure MinGW from %s. MW_MINGW64_LOC was restored ', ...
             'before setup. MATLAB=%s. Original error: %s'], ...
            compiler_root,version,cause.message);
        failure=addCause(failure,cause);
        throwAsCaller(failure);
    end
else
    if isempty(mex.getCompilerConfigurations('C','Selected'))
        mex('-setup','C');
    end
end
selected=mex.getCompilerConfigurations('C','Selected');
selected=selected(strcmpi({selected.Language},'C'));
assert(~isempty(selected),'R4:CompilerNotConfigured','No C compiler is selected after automatic setup.');
if ispc
    assert(any(contains(lower(string({selected.Name})),'mingw')), ...
        'R4:MinGWConfiguration','The selected C compiler is not the configured MinGW installation.');
end
fprintf('C compiler ready: %s\n',selected(1).Name);
end

function reason = requirements_hook_status(generated,source_root)
% Return a rebuild reason only for known missing/stale hook conditions.
reason='';
binary=fullfile(generated,['r4a_lbfgsb_mex.',mexext]);
record=fullfile(generated,'r4a_lbfgsb_build.mat');
if ~isfile(binary), reason='dedicated MEX is missing'; return; end
if ~isfile(record), reason='dedicated MEX build record is missing'; return; end
addpath(generated,'-begin');
rehash;
assert(exist('r4a_lbfgsb_mex','file')==3 && ...
    requirements_same_folder(fileparts(which('r4a_lbfgsb_mex')),generated), ...
    'R4:MixedWholeVariableMex', ...
    'A file shadows this checkout''s r4a_lbfgsb_mex; inspect which r4a_lbfgsb_mex -all.');
saved=load(record,'build_info');
needed={'source_root','gateway_sha256','patched_source_sha256','matlab_release','mex_extension'};
if ~isfield(saved,'build_info') || ~isstruct(saved.build_info) || ...
        ~isscalar(saved.build_info) || ~all(isfield(saved.build_info,needed))
    reason='dedicated MEX build record is incomplete'; return;
end
info=saved.build_info;
if ~requirements_same_folder(info.source_root,source_root)
    reason='L-BFGS-B installation moved or the selected installation changed'; return;
end
if ~strcmp(info.matlab_release,version('-release')) || ~strcmp(info.mex_extension,mexext)
    reason='MATLAB release or platform differs from the dedicated MEX build'; return;
end
try
    r4a_dependencies({'L-BFGS-B'},true);
catch cause
    recoverable={'R4A:MissingHook','R4A:MissingBuildRecord','R4A:StaleHook','R4A:MissingHookSource'};
    if ~any(strcmp(cause.identifier,recoverable)), rethrow(cause); end
    reason=cause.message;
end
end

function package_root = requirements_find_package(requested,kind,repo_root)
% Only inspect existing known layouts; never add guessed paths.
if isstring(requested)
    assert(isscalar(requested),'R4:DependencyPath','Dependency paths must be scalar.');
    requested=char(requested);
end
assert(ischar(requested) && (isempty(requested) || isrow(requested)), ...
    'R4:DependencyPath','Dependency paths must be character rows or scalar strings.');
if ~isempty(requested)
    requested=requirements_absolute_folder(requested);
    assert(requirements_valid_package(requested,kind), ...
        'R4:DependencyPath', ...
        'The configured %s_root does not contain the expected upstream files: %s', ...
        kind,requested);
    package_root=requested;
    return;
end

% Prefer a package bundled in THIS checkout before a previous checkout's path.
if strcmp(kind,'lbfgsb'), patterns={'L-BFGS-B-C*','lbfgsb*'};
else, patterns={'tensorlab*','Tensorlab*','TensorLab*'}; end
local_found={};
for ip=1:numel(patterns)
    entries=dir(fullfile(repo_root,patterns{ip}));
    for ie=1:numel(entries)
        candidate=fullfile(entries(ie).folder,entries(ie).name);
        if entries(ie).isdir && requirements_valid_package(candidate,kind)
            local_found{end+1}=requirements_absolute_folder(candidate); %#ok<AGROW>
        end
    end
end
if ispc
    [~,keep]=unique(lower(string(local_found)),'stable'); local_found=local_found(keep);
else
    local_found=unique(local_found,'stable');
end
assert(numel(local_found)<=1,'R4:MultipleDependencies', ...
    'Multiple %s installations in this checkout; set %s_root explicitly.',kind,kind);
if numel(local_found)==1, package_root=local_found{1}; return; end

% Otherwise reuse the currently resolved installation when its layout is valid.
if strcmp(kind,'lbfgsb')
    entry=which('lbfgsb_wrapper');
    candidate=fileparts(fileparts(entry));
else
    entry=which('nlsb_gndl');
    candidate=fileparts(entry);
end
if ~isempty(entry) && requirements_valid_package(candidate,kind)
    package_root=requirements_absolute_folder(candidate);
    return;
end

% Inspect only the checkout, common dependency containers, and sibling
% package directories. Do not recursively search drives or user folders.
bases={repo_root,fullfile(repo_root,'external'), ...
    fullfile(repo_root,'dependencies'),fullfile(repo_root,'third_party'), ...
    fullfile(repo_root,'toolboxes'),fileparts(repo_root)};
found={};
for ib=1:numel(bases)
    for ip=1:numel(patterns)
        entries=dir(fullfile(bases{ib},patterns{ip}));
        for ie=1:numel(entries)
            if ~entries(ie).isdir, continue; end
            candidate=fullfile(entries(ie).folder,entries(ie).name);
            if requirements_valid_package(candidate,kind)
                found{end+1}=requirements_absolute_folder(candidate); %#ok<AGROW>
            end
        end
    end
end
if ispc
    [~,keep]=unique(lower(string(found)),'stable'); found=found(keep);
else
    found=unique(found,'stable');
end
if isempty(found)
    if strcmp(kind,'lbfgsb')
        layout='Matlab/lbfgsb_wrapper.c and src/lbfgsb.h';
        source='https://github.com/stephenbeckr/L-BFGS-B-C';
    else
        layout='nlsb_gndl.m, cpdgen.m, mtkrprod.m and mpcg.m';
        source='https://www.tensorlab.net/';
    end
    error('R4:DependencyNotFound', ...
        ['Set %s_root to the installed package directory containing %s ', ...
         'and run requirements.m again. Official source: %s. ', ...
         'External packages are not included in this repository.'],kind,layout,source);
end
if numel(found)>1
    error('R4:MultipleDependencies', ...
        'More than one %s installation was found. Set %s_root explicitly:\n%s', ...
        kind,kind,strjoin(found,newline));
end
package_root=found{1};
end

function valid = requirements_valid_package(folder,kind)
valid=false;
if isempty(folder) || ~isfolder(folder), return; end
if strcmp(kind,'lbfgsb')
    valid=isfile(fullfile(folder,'Matlab','lbfgsb_wrapper.c')) && ...
        isfile(fullfile(folder,'src','lbfgsb.h'));
else
    names={'nlsb_gndl.m','cpdgen.m','mtkrprod.m','mpcg.m'};
    valid=all(cellfun(@(name)isfile(fullfile(folder,name)),names));
end
end

function folder = requirements_absolute_folder(folder)
% fileattrib resolves a relative or trailing-separator path without cd.
[ok,attributes]=fileattrib(folder);
assert(ok && isscalar(attributes) && attributes.directory, ...
    'R4:DependencyPath','Directory does not exist: %s',folder);
folder=attributes.Name;
end

function same = requirements_same_folder(a,b)
% A moved/deleted old build root is a mismatch, not an unrelated path error.
same=false;
if ~(ischar(a) || (isstring(a) && isscalar(a))) || ...
        ~(ischar(b) || (isstring(b) && isscalar(b)))
    return;
end
if isempty(a) || isempty(b) || ~isfolder(a) || ~isfolder(b), return; end
[oka,aa]=fileattrib(a); [okb,bb]=fileattrib(b);
if ~oka || ~okb || ~isscalar(aa) || ~isscalar(bb), return; end
if ispc, same=strcmpi(aa.Name,bb.Name); else, same=strcmp(aa.Name,bb.Name); end
end
