function report = r4a_prepare(lbfgsb_root,tensorlab_root)
%R4A_PREPARE Build isolated hooks using the already installed toolboxes.
% r4a_prepare(lbfgsb_root,tensorlab_root)
% With no arguments, infer roots from lbfgsb_wrapper and nlsb_gndl on path.
r4a_setup();
if nargin<1 || isempty(lbfgsb_root)
    binary=which('lbfgsb_wrapper');
    if isempty(binary)
        error('R4A:LBFGSBRoot','Pass the L-BFGS-B-C source root or add its Matlab directory first.');
    end
    lbfgsb_root=fileparts(fileparts(binary));
end
if nargin<2 || isempty(tensorlab_root)
    source=which('nlsb_gndl');
    if isempty(source)
        error('R4A:GNRoot','Pass the Tensorlab root or add it to the path first.');
    end
    tensorlab_root=fileparts(source);
end
addpath(genpath(char(tensorlab_root)),'-begin');
r4a_build_gn(char(tensorlab_root));
r4a_build_lbfgsb(char(lbfgsb_root));
report=r4a_dependencies(r4a_method_ids(),true);
fprintf('Both continuous all-at-once hooks are ready. Next run r4a_check().\n');
end
