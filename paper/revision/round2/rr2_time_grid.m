function grid = rr2_time_grid(histories,indices,max_time)
%RR2_TIME_GRID Preserve genuine short-run records in a common display grid.
% Include each run's actual first/last timestamp and at most 17 evenly spaced
% recorded samples, in addition to the coarse common-budget grid. A run that
% ends before the first coarse-grid interval must not disappear. This only
% chooses display coordinates: interpolation remains confined to each run's
% real support, and no fictitious t=0 observation is added to a trajectory.
assert(isscalar(max_time) && isfinite(max_time) && max_time>0, ...
    'max_time must be finite and positive.');
grid=linspace(0,max_time,301);
for k=reshape(indices,1,[])
    h=histories{k};
    if isempty(h) || ~isfield(h,'t'), continue; end
    t=h.t(:); t=t(isfinite(t) & t>=0 & t<=max_time);
    if isempty(t), continue; end
    take=unique(round(linspace(1,numel(t),min(17,numel(t)))));
    grid=[grid,reshape(t(take),1,[])]; %#ok<AGROW>
end
grid=unique(grid);
end
