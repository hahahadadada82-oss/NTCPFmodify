function root = r4_setup()
% Add only project paths. Install external solvers separately; see README.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root,'ncpd_algos'));
addpath(fullfile(root,'utils'));
addpath(fullfile(root,'utils_result'));
addpath(genpath(here));
end
