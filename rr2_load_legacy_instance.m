function data = rr2_load_legacy_instance(instance_dir,options)
%RR2_LOAD_LEGACY_INSTANCE Read one archived tensor and its saved starts.
% data=rr2_load_legacy_instance(instance_dir,options)
% Required files: Y.mat, X_true.mat, initialset.mat. No data are generated.
% options.variable_names may override the Y/X_true/initialset variable names.
% options.start_indices selects unique saved starts in the requested order;
% an empty list (the default) uses every saved start.
% options.project_initials defaults to true: each selected start is projected
% once onto nonnegative factors. With false, all selected starts must already
% be feasible. The original factors and a projection audit are also returned.
% Y keeps its original signs and scale. Noise parameters are not inferred.

if nargin<2 || isempty(options), options=struct(); end
if ~isstruct(options) || ~isscalar(options)
    error('RR2Legacy:Options','options must be a scalar struct.');
end
allowed={'variable_names','start_indices','project_initials'};
unknown=setdiff(fieldnames(options),allowed);
if ~isempty(unknown)
    error('RR2Legacy:Options','Unknown loader options: %s.',strjoin(unknown,', '));
end
instance_dir=text_value(instance_dir,'instance_dir');
if ~isfolder(instance_dir)
    error('RR2Legacy:Directory','Instance directory does not exist: %s.',instance_dir);
end
[ok,attributes]=fileattrib(instance_dir);
if ~ok
    error('RR2Legacy:Directory','Cannot resolve instance directory: %s.',instance_dir);
end
instance_dir=attributes.Name;

keys={'Y','X_true','initialset'};
variable_names=struct('Y','Y','X_true','X_true','initialset','initialset');
if isfield(options,'variable_names')
    supplied=options.variable_names;
    if ~isstruct(supplied) || ~isscalar(supplied)
        error('RR2Legacy:VariableNames','variable_names must be a scalar struct.');
    end
    fields=fieldnames(supplied);
    unknown=setdiff(fields,keys);
    if ~isempty(unknown)
        error('RR2Legacy:VariableNames','Unknown variable-name keys: %s.',strjoin(unknown,', '));
    end
    for k=1:numel(fields)
        name=text_value(supplied.(fields{k}),['variable_names.',fields{k}]);
        if ~isvarname(name)
            error('RR2Legacy:VariableNames','%s is not a valid MATLAB variable name.',name);
        end
        variable_names.(fields{k})=name;
    end
end
project_initials=true;
if isfield(options,'project_initials')
    value=options.project_initials;
    if ~isscalar(value) || ~(islogical(value) || isnumeric(value)) || ...
            ~isreal(value) || ~isfinite(value) || ~any(value==[0,1])
        error('RR2Legacy:ProjectionOption','project_initials must be scalar true or false.');
    end
    project_initials=logical(value);
end

repo=fileparts(mfilename('fullpath'));
addpath(fullfile(repo,'revision'));
r4_setup();
files=struct(); hashes=struct(); loaded=struct();
for k=1:numel(keys)
    key=keys{k};
    files.(key)=fullfile(instance_dir,[key,'.mat']);
    if ~isfile(files.(key))
        error('RR2Legacy:MissingFile','Required file does not exist: %s.',files.(key));
    end
    hashes.(key)=rr2_file_sha256(files.(key));
end
for k=1:numel(keys)
    key=keys{k}; filename=files.(key); variable=variable_names.(key);
    available=whos('-file',filename);
    names={available.name};
    if ~any(strcmp(variable,names))
        actual=strjoin(names,', ');
        if isempty(actual), actual='(no variables)'; end
        error('RR2Legacy:MissingVariable', ...
            ['Expected variable "%s" in %s. Actual variables: %s. ', ...
             'Set options.variable_names.%s explicitly if its name differs.'], ...
            variable,filename,actual,key);
    end
    value=load(filename,variable);
    loaded.(key)=value.(variable);
end
for k=1:numel(keys)
    key=keys{k};
    if ~strcmp(hashes.(key),rr2_file_sha256(files.(key)))
        error('RR2Legacy:ChangedSource', ...
            'Source file changed while being read: %s. Retry with stable source files.',files.(key));
    end
end

raw=loaded.Y;
if isnumeric(raw)
    if issparse(raw)
        error('RR2Legacy:TensorType','Y must be a dense numeric array or a tensor/sptensor object.');
    end
elseif ~(isa(raw,'tensor') || isa(raw,'sptensor'))
    error('RR2Legacy:TensorType', ...
        'Y has class %s; expected a dense numeric array or a tensor/sptensor object.',class(raw));
end
if ndims(raw)>3
    error('RR2Legacy:TensorOrder','Y must have three modes; a singleton third mode is allowed.');
end
try
    Y=double(raw);
catch cause
    error('RR2Legacy:TensorConversion','Cannot convert Y to a dense double tensor: %s',cause.message);
end
if ~isnumeric(Y) || issparse(Y) || ~isreal(Y) || isempty(Y) || ...
        ndims(Y)>3 || any(~isfinite(Y(:)))
    error('RR2Legacy:TensorValues','Y must be nonempty, finite, real, and dense, with at most three modes.');
end
dims=[size(Y,1),size(Y,2),size(Y,3)];
Utrue=factor_triplet(loaded.X_true,dims,[],true,'X_true');
rank=size(Utrue{1},2);

saved=loaded.initialset;
if ~iscell(saved) || ~isvector(saved) || isempty(saved)
    error('RR2Legacy:InitialLayout', ...
        'initialset must be a nonempty cell vector of saved three-factor cells, or one three-factor cell.');
end
if numel(saved)==3 && all(cellfun(@isnumeric,saved))
    saved={saved};
end
available_starts=numel(saved);
starts=cell(available_starts,1);
for i=1:available_starts
    starts{i}=factor_triplet(saved{i},dims,rank,false,sprintf('initialset{%d}',i));
end
indices=[];
if isfield(options,'start_indices'), indices=options.start_indices; end
if isempty(indices)
    indices=1:available_starts;
elseif ~isnumeric(indices) || ~isreal(indices) || ~isvector(indices) || ...
        any(~isfinite(indices(:))) || any(indices(:)<1) || ...
        any(indices(:)~=floor(indices(:))) || any(indices(:)>available_starts) || ...
        numel(unique(indices))~=numel(indices)
    error('RR2Legacy:StartIndices', ...
        'start_indices must contain unique positive integer indices between 1 and %d.',available_starts);
end
indices=reshape(double(indices),1,[]);
original_initialset=starts(indices);
original_initialset=original_initialset(:);
initialset=original_initialset;
audit=repmat(struct('source_start',0,'negative_entries',0, ...
    'projection_change_norm',0,'projected',false),numel(indices),1);
for i=1:numel(indices)
    negative_entries=0; change_norm=0;
    for n=1:3
        A=original_initialset{i}{n};
        negative_entries=negative_entries+nnz(A<0);
        change_norm=hypot(change_norm,norm(min(A,0),'fro'));
    end
    if negative_entries>0 && ~project_initials
        error('RR2Legacy:InfeasibleStart', ...
            ['Saved start %d contains %d negative factor entries. ', ...
             'Use project_initials=true to project the same start for every method.'], ...
            indices(i),negative_entries);
    end
    if project_initials
        for n=1:3, initialset{i}{n}=max(original_initialset{i}{n},0); end
    end
    audit(i).source_start=indices(i);
    audit(i).negative_entries=negative_entries;
    audit(i).projection_change_norm=change_norm;
    audit(i).projected=project_initials && negative_entries>0;
end

source=struct('instance_dir',instance_dir,'files',files,'sha256',hashes, ...
    'variable_names',variable_names);
data=struct('Y',Y,'Utrue',{Utrue},'initialset',{initialset}, ...
    'original_initialset',{original_initialset},'source_start_indices',indices, ...
    'dims',dims,'rank',rank,'available_starts',available_starts, ...
    'source',source,'initialization_audit',audit);
end

function factors=factor_triplet(value,dims,rank,require_nonnegative,label)
if ~iscell(value) || ~isvector(value) || numel(value)~=3
    error('RR2Legacy:FactorLayout','%s must be a cell vector containing three factor matrices.',label);
end
factors=cell(1,3);
for n=1:3
    A=value{n};
    if ~isnumeric(A) || ~ismatrix(A) || ~isreal(A) || isempty(A) || ...
            any(~isfinite(A(:))) || size(A,1)~=dims(n)
        error('RR2Legacy:FactorValues', ...
            '%s{%d} must be a finite real numeric matrix with %d rows.',label,n,dims(n));
    end
    if isempty(rank), rank=size(A,2); end
    if size(A,2)~=rank || rank<1
        error('RR2Legacy:FactorRank','%s{%d} must have exactly %d columns.',label,n,rank);
    end
    if require_nonnegative && any(A(:)<0)
        error('RR2Legacy:NegativeTruth','%s{%d} contains negative true-factor entries.',label,n);
    end
    factors{n}=full(double(A));
end
end

function value=text_value(value,label)
if isstring(value) && isscalar(value), value=char(value); end
if ~ischar(value) || ~isrow(value) || isempty(value)
    error('RR2Legacy:Text','%s must be a nonempty character row or scalar string.',label);
end
end
