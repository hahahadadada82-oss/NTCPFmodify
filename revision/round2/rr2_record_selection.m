function selection = rr2_record_selection(profile,selected_methods,output_dir,reason)
%RR2_RECORD_SELECTION Record the AUTHOR'S choice after reviewing tau plots.
% selection=rr2_record_selection(pooled,chosen,selection_dir,reason)
% This function never ranks, recommends, adds, or selects methods itself.
% chosen must be an explicitly supplied nonempty subset; its size is not
% constrained to three. The full screening profile is retained as provenance.
if nargin<4, reason='Author selection after reviewing the complete tau plot.'; end
assert(nargin>=3 && ~isempty(selected_methods), ...
    'Review the tau plot, then explicitly supply the methods you want in the median experiment.');
if ischar(profile) || isstring(profile)
    source_file=char(profile);
    if isfolder(source_file), source_file=fullfile(source_file,'pooled_profile.mat'); end
    saved=load(source_file,'pooled');
    assert(isfield(saved,'pooled'),'Use the pooled_profile.mat from stage one.');
    profile=saved.pooled;
    source_file_sha256=rr2_file_sha256(source_file);
else
    source_file='provided pooled structure'; source_file_sha256='';
end
assert(isstruct(profile) && isscalar(profile) && all(isfield(profile, ...
    {'methods','costs','ids','source_directories','source_signature'})), ...
    'Supply the complete pooled profile returned by rr2_pool_profiles.');
source_methods=cellstr(string(profile.methods(:))).';
selected_methods=cellstr(string(selected_methods(:))).';
specs=r4_method_specs(selected_methods,'BF');
assert(~any([specs.legacy_alias]), ...
    'Choose explicit -BF or -AF IDs for Halpern methods; an unqualified family name is ambiguous.');
selected_methods={specs.canonical_id};
assert(all(ismember(selected_methods,source_methods)), ...
    'Every chosen ID must be present in the completed stage-one profile.');
assert(isnumeric(profile.costs) && isreal(profile.costs) && ...
    size(profile.costs,2)==numel(source_methods) && size(profile.costs,1)==numel(profile.ids), ...
    'Profile costs do not match its methods and problem IDs.');
assert(~isempty(profile.ids) && numel(unique(profile.ids))==numel(profile.ids), ...
    'The profile must contain unique paired problems.');
for d=1:numel(profile.source_directories)
    source_dir=profile.source_directories{d};
    complete=load(fullfile(source_dir,'analysis_coverage.mat'),'coverage');
    manifest=load(fullfile(source_dir,'manifest.mat'),'cfg','source_signature');
    assert(complete.coverage.formal_batch_complete, ...
        'Finish the complete screening batch before recording the later comparison subset.');
    assert(isequal(cellstr(string(manifest.cfg.methods(:))).',source_methods) && ...
        strcmp(manifest.source_signature,profile.source_signature), ...
        'Source methods or implementation no longer match the pooled profile.');
end
selection=struct('selected_methods',{selected_methods},'method_specs',specs, ...
    'mode','author_selected','reason',char(string(reason)), ...
    'source_methods',{source_methods},'source_directories',{profile.source_directories}, ...
    'source_signature',profile.source_signature,'source_file',source_file, ...
    'source_file_sha256',source_file_sha256,'source_problem_ids',{profile.ids}, ...
    'source_costs',profile.costs,'n_selected',numel(selected_methods));
if ~isfolder(output_dir), mkdir(output_dir); end
selection_file=fullfile(output_dir,'selection.mat');
if isfile(selection_file)
    prior=load(selection_file,'selection');
    assert(isequal(prior.selection.selected_methods,selected_methods) && ...
        isequaln(prior.selection.source_costs,profile.costs) && ...
        isequal(prior.selection.source_problem_ids,profile.ids) && ...
        strcmp(prior.selection.source_signature,profile.source_signature), ...
        'This selection directory belongs to another choice/profile; choose a new output directory.');
end
save(selection_file,'selection','selected_methods');
chosen=table(selected_methods(:),{specs.family}.',{specs.history}.', ...
    {specs.modification}.',{specs.gamma_rule}.', ...
    'VariableNames',{'method','family','history','modification','gamma_rule'});
writetable(chosen,fullfile(output_dir,'selected_methods.csv'));
fid=fopen(fullfile(output_dir,'selection_policy.txt'),'w');
assert(fid>=0,'Cannot write the manual selection record.');
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Mode: author_selected\nChosen IDs: %s\n',strjoin(selected_methods,', '));
fprintf(fid,'Reason: %s\n',selection.reason);
fprintf(fid,'No automatic ranking, top-three rule, or added baseline is used.\n');
fprintf(fid,'The author chooses the subset after reviewing the complete configured KKT tau plot.\n');
fprintf(fid,'Screening targets and timing denominators remain those of the full stage-one comparison.\n');
fprintf('Recorded author-selected methods: %s\n',strjoin(selected_methods,', '));
end
