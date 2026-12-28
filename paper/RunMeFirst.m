% Add only this implementation, without changing the RNG or clearing the workspace.
ntcpf_workdir = fileparts(mfilename('fullpath'));
addpath(ntcpf_workdir,'-begin');
addpath(fullfile(ntcpf_workdir,'allatonce'),'-begin');
assert(strcmp(r4a_setup(),ntcpf_workdir),'Unexpected experiment directory.');
assert(strcmp(which('HalpernBCD'),fullfile(ntcpf_workdir,'ncpd_algos','HalpernBCD.m')), ...
    'A different HalpernBCD is active. Start from the paper folder in a fresh MATLAB session.');
clear ntcpf_workdir
