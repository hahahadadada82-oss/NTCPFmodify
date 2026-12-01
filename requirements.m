% REQUIREMENTS Configure this checkout and its two external MATLAB solvers.
% Run from the repository root:
%   run('requirements.m');
% Or from another folder:
%   run(fullfile(repo,'requirements.m'));
%
% MATLAB R2024a / Windows is the author's experiment environment. The code
% uses ordinary MATLAB arrays; the old Tensor Toolbox is NOT Tensorlab and
% does not provide the bounded Gauss-Newton solver used here.
%
% EDIT THESE TWO ASSIGNMENTS if automatic discovery cannot find the packages.
% Existing nonempty workspace values are reused, so the paths can instead be
% assigned in the Command Window before this script is run.
% lbfgsb_root must contain Matlab/ and src/ from the official source checkout.
% tensorlab_root must contain nlsb_gndl.m, cpdgen.m, mtkrprod.m and mpcg.m.
if ~exist('lbfgsb_root','var') || isempty(lbfgsb_root)
    lbfgsb_root = '';       % Set to your L-BFGS-B-C root, or leave empty.
end
if ~exist('tensorlab_root','var') || isempty(tensorlab_root)
    tensorlab_root = '';    % Set to your Tensorlab root, or leave empty.
end
%
% External packages are not redistributed or downloaded by this script:
% L-BFGS-B-C: https://github.com/stephenbeckr/L-BFGS-B-C
% Checked source commit: 164463486a20a5185dd087c2636b6b278a297e4b
% Tensorlab: https://www.tensorlab.net/ (observe its license).
% A working existing lbfgsb_wrapper MEX is reused, without recompilation.
% Only a missing MEX triggers r4_build_lbfgsb using a configured C compiler.
% If necessary, configure your already installed compiler with: mex -setup C
% No MATLAB Add-On purchase, automatic compiler installation, restoredefaultpath,
% savepath, clear, or benchmark run is performed by this script.

requirements_root = fileparts(mfilename('fullpath'));
assert(exist(fullfile(requirements_root,'revision','r4_setup.m'),'file')==2, ...
    'R4:RequirementsLocation','Keep requirements.m in the NTCPFmodify repository root.');
addpath(fullfile(requirements_root,'revision'));
r4_setup(); % ncpd_algos, utils, utils_result, revision and its subdirectories

lbfgsb_root = requirements_find_package(lbfgsb_root,'lbfgsb',requirements_root);
tensorlab_root = requirements_find_package(tensorlab_root,'tensorlab',requirements_root);

requirements_lbfgsb_matlab = fullfile(lbfgsb_root,'Matlab');
requirements_binary = fullfile(requirements_lbfgsb_matlab, ...
    ['lbfgsb_wrapper.',mexext]);
addpath(requirements_lbfgsb_matlab,'-begin');
if exist(requirements_binary,'file')~=3
    requirements_compiler = mex.getCompilerConfigurations('C','Selected');
    if isempty(requirements_compiler)
        error('R4:CompilerNotConfigured', ...
            ['The L-BFGS-B-C MEX is missing and no C compiler is configured. ', ...
             'In MATLAB run: mex -setup C. Select a compiler supported by ', ...
             'your MATLAB release, then run requirements.m again. ', ...
             'Your previously successful MinGW64 configuration can be reused.']);
    end
    fprintf('Building the missing L-BFGS-B-C MEX with %s.\n',requirements_compiler.Name);
    requirements_binary = r4_build_lbfgsb(lbfgsb_root);
else
    fprintf('Reusing existing L-BFGS-B-C MEX: %s\n',requirements_binary);
end
assert(exist('lbfgsb_wrapper','file')==3, ...
    'R4:MexNotResolved','MATLAB must resolve lbfgsb_wrapper as a MEX (exist == 3).');

addpath(genpath(tensorlab_root),'-begin');
% Restore project helper precedence for the block methods. The GN adapter
% temporarily gives Tensorlab precedence while its native solver is active.
r4_setup();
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
assert(requirements_same_folder(fileparts(which('lbfgsb_wrapper')), ...
    requirements_lbfgsb_matlab), ...
    'R4:MixedLbfgsb','lbfgsb_wrapper must resolve from the selected lbfgsb_root/Matlab.');

fprintf('\nMATLAB: %s\nPlatform: %s\nProject: %s\n',version,computer,requirements_root);
fprintf('L-BFGS-B-C root: %s\nTensorlab root: %s\n',lbfgsb_root,tensorlab_root);
fprintf('\nResolved project and solver entry points:\n');
requirements_show = {'r4_setup','rr2_stage1_tau','rr2_stage2_median', ...
    'lbfgsb_wrapper','nlsb_gndl','cpdgen','mtkrprod','mpcg','cpd_nls','cpd_core'};
for requirements_i = 1:numel(requirements_show)
    requirements_name = requirements_show{requirements_i};
    requirements_resolved = which(requirements_name);
    if isempty(requirements_resolved)
        requirements_resolved = '(not found; cpd_nls/cpd_core are optional here)';
    end
    fprintf('  %-20s %s\n',requirements_name,requirements_resolved);
end

requirements_methods = r4_method_ids();
requirements_report = r4_dependencies(requirements_methods,true);
fprintf('\nDependencies found for all %d configured methods.\n',numel(requirements_methods));
fprintf(['This checks paths and MEX availability; it does not execute the solvers.\n', ...
    'Before the first formal batch, run the small checks: r4_preflight(true);\n', ...
    'Then run: run(fullfile(requirements_root,''revision'',''round2'',''rr2_stage1_tau.m''));\n', ...
    'Stage 2 remains a separate manual choice after reviewing the tau plot.\n']);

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

% First reuse the currently resolved installation when its layout is valid.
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
if strcmp(kind,'lbfgsb'), patterns={'L-BFGS-B-C*','lbfgsb*'};
else, patterns={'tensorlab*','Tensorlab*','TensorLab*'}; end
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
a=requirements_absolute_folder(a); b=requirements_absolute_folder(b);
if ispc, same=strcmpi(a,b); else, same=strcmp(a,b); end
end
