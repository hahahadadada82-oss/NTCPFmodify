%% REQUIREMENTS: restore the MATLAB environment after restarting a session.
% Set experiment options and dependency paths in run_experiments.m; its
% auto_setup option calls this script for the selected engines only.
% Calling requirements directly prepares AHALS/HER/GN/L-BFGS-B by default.
% No packages are downloaded and no experiments are started. Valid MEX
% binaries are reused; missing or outdated interfaces are built as needed.
if ~exist('mingw_root','var') || isempty(mingw_root), mingw_root='D:\mingw81'; end
if ~exist('lbfgsb_root','var') || isempty(lbfgsb_root), lbfgsb_root=''; end
if ~exist('tensorlab_root','var') || isempty(tensorlab_root), tensorlab_root=''; end
if ~exist('requirements_selected_bases','var') || isempty(requirements_selected_bases)
    requirements_selected_bases={'AHALS','HER','GN','L-BFGS-B'};
end
if ischar(requirements_selected_bases) || isstring(requirements_selected_bases)
    requirements_selected_bases=cellstr(requirements_selected_bases);
end
assert(iscell(requirements_selected_bases) && ~isempty(requirements_selected_bases), ...
    'R4:SelectedDependencies','Select AHALS, HER, GN and/or L-BFGS-B.');
requirements_selected_bases=cellfun(@(x)upper(char(x)), ...
    requirements_selected_bases,'UniformOutput',false);
requirements_selected_bases=unique(requirements_selected_bases,'stable');
assert(all(ismember(requirements_selected_bases,{'AHALS','HER','GN','L-BFGS-B'})), ...
    'R4:SelectedDependencies','Unsupported dependency family.');
requirements_need_lbfgsb=any(strcmp(requirements_selected_bases,'L-BFGS-B'));
requirements_need_gn=any(strcmp(requirements_selected_bases,'GN'));
requirements_root=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(requirements_root,'revision','r4_setup.m')) && ...
    isfile(fullfile(requirements_root,'allatonce','r4a_setup.m')) && ...
    isfile(fullfile(requirements_root,'run_experiments.m')), ...
    'R4:RequirementsLocation','Keep requirements.m and run_experiments.m at the project root.');
addpath(requirements_root,'-begin');
addpath(fullfile(requirements_root,'revision'),'-begin');
r4_setup();
addpath(fullfile(requirements_root,'allatonce'),'-begin');
r4a_setup();
% The unified dense-array kernels do not require Tensor Toolbox. Restore a
% local installation at low priority for older auxiliary scripts if present.
requirements_toolboxes=dir(fullfile(requirements_root,'tensor_toolbox*'));
for requirements_i=1:numel(requirements_toolboxes)
    if requirements_toolboxes(requirements_i).isdir
        addpath(genpath(fullfile(requirements_toolboxes(requirements_i).folder, ...
            requirements_toolboxes(requirements_i).name)),'-end');
    end
end
requirements_mingw_root=''; requirements_compiler_ready=false;
if requirements_need_lbfgsb
    if ispc
        requirements_mingw_root=requirements_restore_mingw(mingw_root);
        mingw_root=requirements_mingw_root;
    end
    lbfgsb_root=requirements_find_package(lbfgsb_root,'lbfgsb',requirements_root);
    requirements_lbfgsb_matlab=fullfile(lbfgsb_root,'Matlab');
    addpath(requirements_lbfgsb_matlab,'-begin');
    requirements_binary=fullfile(requirements_lbfgsb_matlab,['lbfgsb_wrapper.',mexext]);
    requirements_standard_reason=requirements_standard_status(lbfgsb_root,requirements_root);
    if ~isempty(requirements_standard_reason)
        requirements_select_compiler(requirements_mingw_root);
        requirements_compiler_ready=true;
        fprintf('Preparing original L-BFGS-B-C MEX: %s\n',requirements_standard_reason);
        requirements_binary=r4_build_lbfgsb(lbfgsb_root);
    else
        fprintf('Reusing standard L-BFGS-B-C MEX: %s\n',requirements_binary);
    end
    rehash;
    assert(exist('lbfgsb_wrapper','file')==3 && ...
        requirements_same_folder(fileparts(which('lbfgsb_wrapper')),requirements_lbfgsb_matlab), ...
        'R4:MixedLbfgsb','The standard MEX must resolve from the selected lbfgsb_root/Matlab.');
    requirements_standard_reason=requirements_standard_status(lbfgsb_root,requirements_root);
    assert(isempty(requirements_standard_reason),'R4:OriginalLbfgsbBuild', ...
        'The original MEX build could not be verified: %s',requirements_standard_reason);
end
if requirements_need_gn
    tensorlab_root=requirements_find_package(tensorlab_root,'tensorlab',requirements_root);
    addpath(genpath(tensorlab_root),'-begin');
    r4a_setup(); rehash;
    requirements_tensorlab_functions={'nlsb_gndl','cpdgen','mtkrprod','mpcg'};
    for requirements_i=1:numel(requirements_tensorlab_functions)
        requirements_name=requirements_tensorlab_functions{requirements_i};
        requirements_resolved=which(requirements_name);
        assert(~isempty(requirements_resolved) && ...
            requirements_same_folder(fileparts(requirements_resolved),tensorlab_root), ...
            'R4:MixedTensorlab','%s must resolve from the selected Tensorlab installation.',requirements_name);
    end
    requirements_gn=r4a_dependencies({'GN'},true);
end
if requirements_need_lbfgsb
    requirements_generated=fullfile(requirements_root,'allatonce','generated');
    requirements_rebuild_reason=requirements_hook_status(requirements_generated,lbfgsb_root);
    if ~isempty(requirements_rebuild_reason)
        fprintf('Preparing whole-variable L-BFGS-B hook: %s\n',requirements_rebuild_reason);
        if ~requirements_compiler_ready
            requirements_select_compiler(requirements_mingw_root);
            requirements_compiler_ready=true;
        end
        r4a_build_lbfgsb(lbfgsb_root);
    else
        fprintf('Reusing whole-variable L-BFGS-B MEX: %s\n',which('r4a_lbfgsb_mex'));
    end
    r4a_setup(); rehash;
    assert(exist('r4a_lbfgsb_mex','file')==3 && ...
        requirements_same_folder(fileparts(which('r4a_lbfgsb_mex')),requirements_generated), ...
        'R4:WholeVariableMex','The dedicated MEX must resolve from this project''s allatonce/generated.');
end
requirements_report=r4a_dependencies(requirements_selected_bases,true);
assert(requirements_report.all_available);
fprintf('\nMATLAB: %s\nPlatform: %s\nProject: %s\n',version,computer,requirements_root);
fprintf('Selected engines: %s\n',strjoin(requirements_selected_bases,', '));
if requirements_need_lbfgsb
    if ispc, fprintf('MinGW root: %s\n',requirements_mingw_root); end
    fprintf('L-BFGS-B-C root: %s\n',lbfgsb_root);
end
if requirements_need_gn, fprintf('Tensorlab root: %s\n',tensorlab_root); end
fprintf('\nResolved project and selected solver entry points:\n');
requirements_show={'run_experiments','r4_setup','r4a_setup','r4a_run_block'};
if requirements_need_lbfgsb
    requirements_show=[requirements_show,{'lbfgsb_wrapper','r4a_lbfgsb_mex'}];
end
if requirements_need_gn
    requirements_show=[requirements_show,{'nlsb_gndl','cpdgen','mtkrprod','mpcg'}];
end
for requirements_i=1:numel(requirements_show)
    requirements_name=requirements_show{requirements_i};
    requirements_resolved=which(requirements_name);
    assert(~isempty(requirements_resolved),'R4:EntryPoint','Missing %s from the current project path.',requirements_name);
    fprintf('  %-22s %s\n',requirements_name,requirements_resolved);
end
fprintf(['\nEnvironment ready. Edit the configuration block in run_experiments.m and run that file.\n', ...
    'auto_setup=true restores paths and interfaces for the selected methods.\n', ...
    'See README.md for screen, explicit method selection, safeguard studies and unchecked supplements.\n', ...
    'The synthetic paper workflow uses profiles and endpoint distributions; median plots remain optional.\n', ...
    'Original real-data median and downstream workflows are preserved.\n', ...
    'AHALS/HER-only experiments do not require Tensorlab, MEX or MinGW.\n']);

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

function reason = requirements_standard_status(source_root,repo_root)
% Legacy official wrappers used uninitialized wa. Rebuild them once, and
% verify the copied-wrapper policy plus every native source/header/binary.
reason='';
matlab_dir=fullfile(source_root,'Matlab');
binary=fullfile(matlab_dir,['lbfgsb_wrapper.',mexext]);
record=fullfile(matlab_dir,'r4_lbfgsb_build.mat');
if ~isfile(binary), reason='standard MEX is missing'; return; end
if ~isfile(record), reason='initialized-workspace build record is missing'; return; end
try
    saved=load(record,'build_info');
catch
    reason='standard MEX build record cannot be read'; return;
end
needed={'schema','workspace_policy','source_root','upstream_wrapper_sha256', ...
    'patched_wrapper_sha256','source_files','source_sha256','builder_sha256', ...
    'patcher_sha256','binary_sha256','matlab_release','mex_extension'};
if ~isfield(saved,'build_info') || ~isstruct(saved.build_info) || ...
        ~isscalar(saved.build_info) || ~all(isfield(saved.build_info,needed))
    reason='standard MEX build record is incomplete'; return;
end
info=saved.build_info;
if ~strcmp(info.schema,'r4_lbfgsb_zero_workspace_v1') || ...
        ~strcmp(info.workspace_policy,'zero_initialized_wa')
    reason='standard MEX does not certify initialized native work storage'; return;
end
if ~requirements_same_folder(info.source_root,source_root)
    reason='standard MEX source installation changed'; return;
end
if ~strcmp(info.matlab_release,version('-release')) || ~strcmp(info.mex_extension,mexext)
    reason='MATLAB release or platform differs from the standard MEX build'; return;
end
baselines=fullfile(repo_root,'revision','baselines');
if ~strcmp(info.builder_sha256,requirements_file_hash(fullfile(baselines,'r4_build_lbfgsb.m'))) || ...
        ~strcmp(info.patcher_sha256,requirements_file_hash(fullfile(baselines,'r4_patch_lbfgsb_wrapper.m')))
    reason='standard MEX builder or workspace-initialization patch changed'; return;
end
wrapper=fullfile(matlab_dir,'lbfgsb_wrapper.c');
if ~strcmp(info.upstream_wrapper_sha256,requirements_file_hash(wrapper)) || ...
        ~strcmp(info.patched_wrapper_sha256,requirements_text_hash(r4_patch_lbfgsb_wrapper(fileread(wrapper))))
    reason='standard MEX wrapper source changed'; return;
end
expected={'src/lbfgsb.c','src/linesearch.c','src/subalgorithms.c','src/print.c', ...
    'src/linpack.c','src/miniCBLAS.c','src/timer.c','src/lbfgsb.h'};
if ~isequal(info.source_files,expected) || ~iscell(info.source_sha256) || ...
        numel(info.source_sha256)~=numel(expected)
    reason='standard MEX native-source record is incomplete'; return;
end
for j=1:numel(expected)
    path=fullfile(source_root,strrep(expected{j},'/',filesep));
    if ~isfile(path)
        reason=['standard MEX native source is missing: ',expected{j}]; return;
    end
    if ~strcmp(info.source_sha256{j},requirements_file_hash(path))
        reason=['standard MEX native source changed: ',expected{j}]; return;
    end
end
if ~strcmp(info.binary_sha256,requirements_file_hash(binary))
    reason='standard MEX binary differs from its initialized-workspace build record';
end
end

function value=requirements_file_hash(path)
fid=fopen(path,'rb');
if fid<0, error('R4:BuildProvenance','Cannot read build input: %s',path); end
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8'));
raw=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(raw,2).',1,[]));
end

function value=requirements_text_hash(text)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(unicode2native(text,'UTF-8')),'int8'));
raw=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(raw,2).',1,[]));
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
