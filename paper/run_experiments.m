function report = run_experiments(profile, action, options)
%RUN_EXPERIMENTS Run or inspect one synthetic experiment from the paper.
%   run_experiments('screen','plan')
%   run_experiments('screen','new',options)
%   See README.md or run_paper_experiments for the full list of presets.
if nargin<1, profile='screen'; end
if nargin<2, action='plan'; end
if nargin<3, options=struct(); end
report=run_paper_experiments(profile,action,options);
end
