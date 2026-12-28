function reports = plot_real_median_selected(study_root,dataset_names,time_limit,best_selection_mode)
%PLOT_REAL_MEDIAN_SELECTED Redraw exactly seven paper methods, no solves.
%   plot_real_median_selected()
%   plot_real_median_selected('real_s10_d03_off',{'enron','coil20'},50)
%   Use [] as the third argument to restore actual longest-runtime axes.
%   plot_real_median_selected('allatonce/results/real_data/enron_r5',{'enron'})
%
% Default ranks: Enron=5, COIL-20=20, neuronal=20.
% The pointwise median and the original per-start all-method reference are
% unchanged. Only the plotted methods/legend change; old figures remain.
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(study_root)
    study_root='real_s10_d03_off';
end
study_root=char(string(study_root));
if ~isfolder(study_root)
    study_root=fullfile(root,'allatonce','results','real_data',study_root);
end
assert(isfolder(study_root),'Missing real-data study directory: %s',study_root);
default_selection=nargin<2||isempty(dataset_names);
if default_selection, dataset_names={'enron','coil20','neuronal'}; end
dataset_names=cellstr(string(dataset_names(:))).';
assert(~isempty(dataset_names)&&numel(unique(dataset_names))==numel(dataset_names)&&...
    all(ismember(dataset_names,{'enron','coil20','neuronal'})), ...
    'Select enron, coil20 and/or neuronal.');
ranks=struct('enron',5,'coil20',20,'neuronal',20);
methods={'HER','GN','L-BFGS-B','AHALS-HFA-E-BF','AHALS-HFB-E-BF', ...
    'AHALS-HFB-R-AF','AHALS-HA-R-AF'};
labels={'HER','GN','L-BFGS-B','AHALS-HFAEBF','AHALS-HFBEBF', ...
    'AHALS-HFBRAF','AHALS-HARAF'};
if nargin<3, time_limit=50; end
if nargin<4, best_selection_mode='full_run'; end
best_selection_mode=lower(char(string(best_selection_mode)));
assert(ismember(best_selection_mode,{'full_run','within_plot_time'}),'Invalid best_selection_mode.');
if isempty(time_limit)
    time_tag='actualmax';
else
    validateattributes(time_limit,{'numeric'},{'real','finite','scalar','positive'});
    time_tag=['t',strrep(sprintf('%.12g',time_limit),'.','p'),'s'];
end
opts=struct('methods',{methods},'labels',{labels},'time_limit',time_limit, ...
    'best_selection_mode',best_selection_mode);
reports=struct();
for ii=1:numel(dataset_names)
    data=dataset_names{ii};
    result_dir=fullfile(study_root,data,sprintf('rank_%02d',ranks.(data)));
    mf=fullfile(result_dir,'manifest.mat');
    if ~isfile(mf)&&default_selection
        fprintf('[skip] No saved %s R=%d experiment at %s\n',data,ranks.(data),result_dir);
        continue;
    end
    assert(isfile(mf),'Missing saved real-data experiment: %s',result_dir);
    M=load(mf,'cfg');
    assert(M.cfg.starts==10,'Expected ten shared starts; manifest contains %d: %s',M.cfg.starts,result_dir);
    absent=methods(~ismember(methods,cellstr(string(M.cfg.methods(:)))));
    assert(isempty(absent),'Requested methods not in manifest: %s',strjoin(absent,', '));
    destination=fullfile(result_dir,['median_selected7_',time_tag,'_',best_selection_mode]);
    fprintf('\n[real median] %s R=%d; %d starts; exactly %d displayed methods.\n', ...
        data,ranks.(data),M.cfg.starts,numel(methods));
    reports.(data)=r4u_plot_real_median(result_dir,destination,opts);
    assert(isequal(reports.(data).methods,methods),'Unexpected plot method ordering.');
    fprintf('Saved raw median: %s\n',fullfile(destination,'median_fit.pdf'));
    fprintf('Saved best-run curves: %s\n',fullfile(destination,'best_fit.pdf'));
    fprintf('Time-axis verification: %s\n',fullfile(destination,'plot_axis_limits.csv'));
end
assert(~isempty(fieldnames(reports)),'No saved real-data rank directory was found.');
end
