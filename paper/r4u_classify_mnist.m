function [results,summary] = r4u_classify_mnist(outdir,testfile,options)
%R4U_CLASSIFY_MNIST Strict held-out test classification of an MNIST CP model.
% [results,summary] = r4u_classify_mnist(outdir,testfile,options)
% outdir is the completed train-only r4u_run_real result directory.
% testfile contains Y_test, test_labels and metadata from r4u_prepare_mnist.
% All methods use the same split, paired starts, endpoint/NNLS/SVM policy.
% The (normalized) spatial dictionary is frozen before test encoding.
% No CP solve, test-label tuning, or decomposition refit is performed here.
% Report all valid last-in-budget representations, regardless of CP KKT hit.
% Requires Statistics and Machine Learning Toolbox for the linear ECOC-SVM.
% A batched nonnegative solver handles test encoding; lsqnonneg is a fallback.
if nargin<3 || isempty(options), options=struct(); end
defaults=struct('methods',{{}},'encoding_tol',1e-7, ...
    'encoding_max_iters',400,'encoding_batch_size',256, ...
    'svm_box_constraint',1,'save_plot',true);
assert(isstruct(options) && isscalar(options),'Expected scalar options struct.');
assert(all(ismember(fieldnames(options),fieldnames(defaults))), ...
    'Unknown MNIST classifier option.');
for key=reshape(fieldnames(defaults),1,[])
    if ~isfield(options,key{1}), options.(key{1})=defaults.(key{1}); end
end
validateattributes(options.encoding_tol,{'numeric'},{'real','finite','scalar','positive','<=',1e-3});
validateattributes(options.encoding_max_iters,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(options.encoding_batch_size,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(options.svm_box_constraint,{'numeric'},{'real','finite','scalar','positive'});
assert(isscalar(options.save_plot) && ...
    (islogical(options.save_plot) || (isnumeric(options.save_plot)&&ismember(options.save_plot,[0 1]))), ...
    'save_plot must be true or false.');
for required={'templateSVM','fitcecoc','prctile'}
    assert(~isempty(which(required{1})), ...
        'Statistics and Machine Learning Toolbox required: %s missing.',required{1});
end
r4a_setup();
manifest=fullfile(outdir,'manifest.mat');
assert(isfile(manifest),'Missing training-study manifest.');
assert(isfile(testfile),'Missing prepared MNIST test file.');
M=load(manifest,'cfg','labels','metadata','data_scale');
assert(all(isfield(M,{'cfg','labels','metadata','data_scale'})), ...
    'Training manifest lacks cfg, labels, metadata or data_scale.');
cfg=M.cfg;
assert(cfg.datasets==1 && cfg.cases.id>0 && ...
    isequal(double(cfg.cases.dims(:).'),[28 28 numel(M.labels)]), ...
    'Expected single train-only MNIST tensor size 28 x 28 x N.');
assert(all(isfield(cfg,{'input_file','input_sha256','methods','starts','kkt_target','max_time'})), ...
    'Unexpected training manifest schema; use the current r4u_run_real driver.');
assert(isfinite(cfg.max_time) && cfg.max_time>0,'Invalid saved budget.');
assert(isscalar(M.data_scale) && isfinite(M.data_scale) && M.data_scale>0, ...
    'Invalid saved training data scale.');
assert(isfile(cfg.input_file),'Cannot find the saved training tensor: %s',cfg.input_file);
assert(strcmp(char(rr2_file_sha256(cfg.input_file)),char(cfg.input_sha256)), ...
    'Saved training tensor checksum changed; classification aborted.');
orig=load(cfg.input_file,'metadata','labels');
assert(isfield(orig,'metadata') && isfield(orig,'labels') && ...
    isequaln(orig.metadata,M.metadata) && isequaln(orig.labels(:),M.labels(:)), ...
    'Training metadata or labels differ from the saved run.');
T=load(testfile,'Y_test','test_labels','metadata');
assert(all(isfield(T,{'Y_test','test_labels','metadata'})), ...
    'Prepared test MAT must contain Y_test, test_labels, metadata.');
assert_split(M.metadata,T.metadata);
labels=double(M.labels(:)); test_labels=double(T.test_labels(:));
assert(numel(labels)==cfg.cases.dims(3) && ...
    numel(labels)==M.metadata.n_train && numel(test_labels)==T.metadata.n_test, ...
    'Label counts differ from the saved MNIST split.');
assert(isequal(unique(labels),(0:9).') && isequal(unique(test_labels),(0:9).') && ...
    isequal(accumarray(labels+1,1,[10 1]),M.metadata.train_class_counts(:)) && ...
    isequal(accumarray(test_labels+1,1,[10 1]),M.metadata.test_class_counts(:)), ...
    'Label counts must agree with the saved official split.');
assert(isnumeric(T.Y_test) && isreal(T.Y_test) && ~issparse(T.Y_test) && ...
    isequal(size(T.Y_test),[28 28 numel(test_labels)]) && ...
    all(isfinite(T.Y_test(:))) && all(T.Y_test(:)>=0 & T.Y_test(:)<=1), ...
    'Test tensor must be finite nonnegative 28 x 28 x N on [0,1].');
% The saved split identity is not just a name: verify the held-out payload.
raw=uint8(round(255*T.Y_test));
assert(all(T.Y_test(:)==double(raw(:))./255) && ...
    strcmp(hash_bytes(raw),char(M.metadata.test_images_sha256)) && ...
    strcmp(hash_bytes(uint8(test_labels)),char(M.metadata.test_labels_sha256)) && ...
    strcmp(hash_bytes(uint8(labels)),char(M.metadata.train_labels_sha256)), ...
    'MNIST payload checksum or label identity changed.');
clear raw;
test_sha256=rr2_file_sha256(testfile);
% Normalize test data by the TRAINING model's recorded scaling (never test norm).
Xtest=reshape(double(T.Y_test),784,[])/M.data_scale;
test_metadata=T.metadata; clear T orig;
methods=options.methods;
if isempty(methods), methods=cfg.methods; end
if ischar(methods)||isstring(methods), methods=cellstr(methods); end
assert(iscellstr(methods) && ~isempty(methods),'Specify a list of saved method IDs.');
methods=methods(:).';
assert(numel(unique(methods))==numel(methods) && all(ismember(methods,cfg.methods)), ...
    'Choose unique existing method IDs from the manifest.');
ns=cfg.starts; nm=numel(methods); cls=cfg.cases.id; R=cfg.cases.rank;
for j=1:ns
    for k=1:nm
        file=runfile(outdir,cls,j,methods{k});
        assert(isfile(file),'Complete all requested paired solves first: %s',file);
    end
end
saved_rng=rng; cleanup=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
classifier=struct('kernel','linear','box_constraint',options.svm_box_constraint, ...
    'standardize',true,'coding','onevsone', ...
    'protocol',['Strict inductive: CP uses selected official training-only images; ', ...
          'unit-norm spatial dictionaries are frozen; test coded by NNLS; ', ...
          'SVM uses train features/labels only; no test-label tuning.'], ...
    'feature_source','Last valid accepted in-budget factors; inactive columns are zero', ...
    'encoding_solver','Batched FISTA with projected-KKT validation and lsqnonneg fallback', ...
    'encoding_tol',options.encoding_tol,'encoding_max_iters',options.encoding_max_iters, ...
    'encoding_batch_size',options.encoding_batch_size, ...
    'encoding_metric','norm(z-max(z-(D''*(D*z-y)),0),Inf)/max(1,norm(D''*y,Inf))');
row0=struct('start',0,'method','','classifier_seed',0,'n_train',numel(labels), ...
    'n_test',numel(test_labels),'rank',R,'accuracy',NaN,'feature_valid',false, ...
    'encoding_valid',false,'classification_valid',false,'classification_status','', ...
    'solver_status','','kkt_reached_within_budget',false,'endpoint_valid',false, ...
    'endpoint_seconds',NaN,'endpoint_iteration',NaN,'decomposition_seconds',NaN, ...
    'dictionary_seconds',NaN,'test_encoding_seconds',NaN,'classifier_training_seconds',NaN, ...
    'prediction_seconds',NaN,'total_seconds',NaN,'active_components',0, ...
    'encoding_fallback_count',NaN,'encoding_unconverged_count',NaN, ...
    'encoding_max_kkt',NaN,'f_data',NaN,'F_xi',NaN,'kkt_relative',NaN,'relative_residual',NaN);
rows=repmat(row0,ns*nm,1); predictions=cell(ns,nm); acc=NaN(ns,nm); count=0;
for j=1:ns
    shared_U0={};
    for k=1:nm
        method=methods{k}; count=count+1; row=row0;
        row.start=j; row.method=method;
        row.classifier_seed=mod(double(cfg.seed)+950000+j,2^32);
        stored=load(runfile(outdir,cls,j,method),'result'); r=stored.result;
        assert(strcmp(r.method,method) && r.start==j && r.dataset==1 && r.class_id==cls, ...
            'Run file identity differs from the manifest.');
        assert(isfield(r,'U0'),'Missing paired initial factors.');
        if k==1, shared_U0=r.U0;
        else, assert(isequaln(shared_U0,r.U0),'Paired initializations differ at start %d.',j); end
        [hit_time,~]=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
        row.solver_status=char(r.status);
        row.kkt_reached_within_budget=isfinite(hit_time);
        row.decomposition_seconds=r.runtime;
        ep=endpoint(r,cfg);
        row.endpoint_valid=ep.valid;
        if ep.valid
            row.endpoint_seconds=ep.time; row.endpoint_iteration=ep.iteration;
            row.f_data=ep.fit; row.F_xi=ep.F; row.kkt_relative=ep.kkt_rel;
            if isfield(r,'normY2') && isfinite(r.normY2) && r.normY2>0
                row.relative_residual=sqrt(2*ep.fit/r.normY2);
            end
            % Only the train CP factors are used to construct these features.
            % Test labels first occur at the evaluation line AFTER prediction.
            try
                timer=tic;
                [D,train_codes,active]=r4u_mnist_frozen_dictionary(ep.factors);
                row.dictionary_seconds=toc(timer);
                row.active_components=nnz(active);
                row.feature_valid=true;
            catch ME
                row.classification_status=['invalid_dictionary: ',ME.identifier];
                warning('R4U:MNISTDictionary','%s start %d: %s',method,j,ME.message);
            end
            if row.feature_valid
                try
                    timer=tic;
                    [codes,encoding]=r4u_mnist_encode_nnls(D,Xtest,options);
                    row.test_encoding_seconds=toc(timer);
                    row.encoding_fallback_count=encoding.fallback_count;
                    row.encoding_unconverged_count=encoding.unconverged_count;
                    row.encoding_max_kkt=encoding.max_kkt;
                    row.encoding_valid=encoding.unconverged_count==0;
                    if ~row.encoding_valid
                        row.classification_status='test_encoding_not_converged';
                    end
                catch ME
                    row.classification_status=['encoding_error: ',ME.identifier];
                    warning('R4U:MNISTEncoding','%s start %d: %s',method,j,ME.message);
                end
                if row.encoding_valid
                    try
                        % Restore identically zero inactive features. Their
                        % zero training variance is identical in test data.
                        test_codes=zeros(numel(test_labels),R);
                        test_codes(:,active)=codes.';
                        % Fit train-only SVM. Constant dimensions contain no
                        % train signal; discard them using training variance
                        % alone, before viewing test labels.
                        keep=std(train_codes,0,1)>0;
                        assert(any(keep),'All training features are constant.');
                        learner=templateSVM('KernelFunction','linear', ...
                            'Standardize',true,'BoxConstraint',options.svm_box_constraint);
                        rng(row.classifier_seed,'twister');
                        timer=tic;
                        model=fitcecoc(train_codes(:,keep),labels,'Learners',learner, ...
                            'Coding','onevsone','ClassNames',(0:9).');
                        row.classifier_training_seconds=toc(timer);
                        timer=tic; predicted=predict(model,test_codes(:,keep));
                        row.prediction_seconds=toc(timer);
                        assert(numel(predicted)==numel(test_labels) && ...
                            all(ismember(predicted,(0:9).')), 'Invalid predicted labels.');
                        predictions{j,k}=predicted;
                        row.accuracy=mean(predicted(:)==test_labels);
                        row.classification_valid=true; row.classification_status='success';
                        row.total_seconds=row.decomposition_seconds+row.dictionary_seconds+ ...
                            row.test_encoding_seconds+row.classifier_training_seconds+row.prediction_seconds;
                        acc(j,k)=100*row.accuracy;
                    catch ME
                        row.classification_status=['classifier_error: ',ME.identifier];
                        warning('R4U:MNISTClassifier','%s start %d: %s',method,j,ME.message);
                    end
                end
            end
        else
            row.classification_status='no_valid_in_budget_endpoint';
        end
        rows(count)=row;
        fprintf('[MNIST] start %d/%d | %s | CP KKT hit=%d | accuracy %.3f%% | %s\n', ...
            j,ns,method,row.kkt_reached_within_budget,100*row.accuracy,row.classification_status);
        clear stored r ep D codes encoding train_codes test_codes predicted model;
    end
end
results=struct2table(rows);
common=all(isfinite(acc),2);
s0=struct('method','','trials',ns,'valid_endpoint_trials',0,'valid_feature_trials',0, ...
    'valid_encoding_trials',0,'valid_accuracy_trials',0,'kkt_success_count',0, ...
    'mean_accuracy_percent',NaN,'std_accuracy_percent',NaN,'median_accuracy_percent',NaN, ...
    'q1_accuracy_percent',NaN,'q3_accuracy_percent',NaN, ...
    'common_valid_paired_trials',nnz(common),'common_valid_mean_accuracy_percent',NaN, ...
    'common_valid_std_accuracy_percent',NaN,'median_decomposition_seconds',NaN, ...
    'median_test_encoding_seconds',NaN,'median_classifier_seconds',NaN, ...
    'median_total_seconds',NaN);
summary_rows=repmat(s0,nm,1);
for k=1:nm
    sub=results(strcmp(results.method,methods{k}),:); item=s0;
    item.method=methods{k};
    item.valid_endpoint_trials=nnz(sub.endpoint_valid);
    item.valid_feature_trials=nnz(sub.feature_valid);
    item.valid_encoding_trials=nnz(sub.encoding_valid);
    item.valid_accuracy_trials=nnz(sub.classification_valid);
    item.kkt_success_count=nnz(sub.kkt_reached_within_budget);
    x=acc(:,k); x=x(isfinite(x));
    if ~isempty(x)
        item.mean_accuracy_percent=mean(x);
        item.std_accuracy_percent=std(x); item.median_accuracy_percent=median(x);
        q=prctile(x,[25 75]); item.q1_accuracy_percent=q(1); item.q3_accuracy_percent=q(2);
    end
    if any(common)
        item.common_valid_mean_accuracy_percent=mean(acc(common,k));
        item.common_valid_std_accuracy_percent=std(acc(common,k));
    end
    item.median_decomposition_seconds=finite_median(sub.decomposition_seconds);
    item.median_test_encoding_seconds=finite_median(sub.test_encoding_seconds(sub.classification_valid));
    item.median_classifier_seconds=finite_median( ...
        sub.classifier_training_seconds(sub.classification_valid)+sub.prediction_seconds(sub.classification_valid));
    item.median_total_seconds=finite_median(sub.total_seconds);
    summary_rows(k)=item;
end
summary=struct2table(summary_rows);
writetable(results,fullfile(outdir,'mnist_classification_by_trial.csv'));
writetable(summary,fullfile(outdir,'mnist_classification_summary.csv'));
train_metadata=M.metadata; train_labels=labels; %#ok<NASGU>
save(fullfile(outdir,'mnist_classification.mat'), ...
    'results','summary','acc','classifier','options','predictions','cfg','methods', ...
    'train_metadata','test_metadata','train_labels','test_labels','test_sha256','-v7');
if options.save_plot
    if isempty(which('boxplot'))
        warning('R4U:MNISTPlot','boxplot unavailable; CSV and MAT were saved.');
    else
        try
            draw_plot(acc,methods,ns,fullfile(outdir,'mnist_classification.pdf'));
        catch ME
            warning('R4U:MNISTPlot','Could not export accuracy plot: %s',ME.message);
        end
    end
end
fprintf('Saved strict held-out MNIST classification results in %s\n',outdir);
end

function assert_split(train,test)
required={'dataset_name','role','split_id','split_seed','train_per_class','test_per_class', ...
    'train_indices','test_indices','n_train','n_test','source_sha256', ...
    'train_class_counts','test_class_counts','train_images_sha256','train_labels_sha256', ...
    'test_images_sha256','test_labels_sha256'};
assert(all(isfield(train,required))&&all(isfield(test,required)), ...
    'Prepared manifest lacks MNIST split provenance.');
assert(strcmp(char(string(train.dataset_name)),'mnist') && ...
    strcmp(char(string(test.dataset_name)),'mnist') && ...
    strcmp(char(string(train.role)),'train') && strcmp(char(string(test.role)),'test'), ...
    'Use the official train-only and separate test-only prepared MAT files.');
for key=required
    if ~strcmp(key{1},'role')
        assert(isequaln(train.(key{1}),test.(key{1})), ...
            'Training and test split identities differ: %s.',key{1});
    end
end
assert(isequaln(rmfield(train,'role'),rmfield(test,'role')), ...
    'Train and test provenance metadata differ.');
assert(numel(unique(train.train_indices(:)))==train.n_train && ...
    numel(unique(test.test_indices(:)))==test.n_test && ...
    all(train.train_indices(:)>=1 & train.train_indices(:)<=60000) && ...
    all(test.test_indices(:)>=1 & test.test_indices(:)<=10000), ...
    'Invalid or duplicate official sample indices.');
end

function sig=hash_bytes(bytes)
digest=java.security.MessageDigest.getInstance('SHA-256');
bytes=uint8(bytes(:)); block=1024*1024;
for a=1:block:numel(bytes)
    b=min(a+block-1,numel(bytes));
    digest.update(typecast(bytes(a:b),'int8'));
end
raw=typecast(digest.digest(),'uint8');
sig=lower(reshape(dec2hex(raw,2).',1,[]));
end

function ep=endpoint(r,cfg)
assert(isfield(r,'budget_endpoint'), ...
    'Requires current r4u solver result budget_endpoint, not a legacy late final iterate.');
ep=r.budget_endpoint;
assert(all(isfield(ep,{'valid','factors','time','iteration','trace_index','fit','F','kkt_rel'})), ...
    'Malformed budget_endpoint.');
ep.valid=ep.valid && isfinite(ep.time) && ep.time>=0 && ep.time<=cfg.max_time && ...
    isfinite(ep.fit) && ep.fit>=0 && isfinite(ep.F) && ep.F>=0 && ...
    isfinite(ep.kkt_rel) && ep.kkt_rel>=0;
% Verify the retained tuple is the actual LAST accepted point within
% the shared time budget, not a later terminal fit or best-fit point.
t=r.trace.t(:);
eligible=logical(r.trace.is_accepted(:))&isfinite(t)&t>=0&t<=cfg.max_time;
last=find(eligible,1,'last');
if isempty(last)
    assert(~ep.valid && isnan(ep.trace_index),'Invalid out-of-budget endpoint.');
else
    assert(ep.trace_index==last && ep.time==t(last) && ...
        ep.iteration==r.trace.iter(last) && isequaln(ep.fit,r.trace.fit(last)) && ...
        isequaln(ep.F,r.trace.F(last)) && isequaln(ep.kkt_rel,r.trace.kkt_rel(last)), ...
        'Budget endpoint differs from last accepted in-budget scalar history.');
end
if ~ep.valid, return; end
d=double(cfg.cases.dims(:)); R=cfg.cases.rank;
if ~iscell(ep.factors)||numel(ep.factors)~=3, ep.valid=false; return; end
for i=1:3
    a=ep.factors{i};
    ep.valid=ep.valid && isnumeric(a) && isreal(a) && isequal(size(a),[d(i) R]) && ...
        all(isfinite(a(:))) && all(a(:)>=0);
end
end

function filename=runfile(outdir,case_id,j,method)
id=sprintf('c%02d_d001_i%03d',case_id,j);
key=regexprep(method,'[^a-zA-Z0-9]','_');
filename=fullfile(outdir,'runs',[id,'_',key,'.mat']);
end

function value=finite_median(x)
x=x(isfinite(x));
value=NaN; if ~isempty(x), value=median(x); end
end

function draw_plot(acc,methods,ns,file)
nm=numel(methods); palette=lines(nm);
shortnames=strrep(methods,'AHALS-','');
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2 2 max(19,nm*1.25) 10]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig);
nonempty=any(isfinite(acc),1);
if any(nonempty)
    positions=find(nonempty);
    boxplot(ax,acc(:,nonempty),'Positions',positions,'Labels',shortnames(nonempty), ...
        'Colors',palette(nonempty,:),'Symbol','');
    hold(ax,'on');
    for k=1:nm
        good=isfinite(acc(:,k)); jj=find(good);
        plot(ax,k+0.06*sin(1.9*jj),acc(good,k),'o','MarkerSize',3, ...
            'MarkerEdgeColor',palette(k,:),'LineStyle','none');
    end
else
    text(ax,(nm+1)/2,50,'No valid classification values','HorizontalAlignment','center');
end
xlim(ax,[0.5 nm+0.5]); xticks(ax,1:nm); ticktext=cell(1,nm);
for k=1:nm
    ticktext{k}=sprintf('%s (%d/%d)',shortnames{k},nnz(isfinite(acc(:,k))),ns);
end
xticklabels(ax,ticktext); xtickangle(ax,25); ylabel(ax,'Held-out accuracy (%)');
title(ax,sprintf('MNIST: %d paired CP starts; official held-out test only',ns));
grid(ax,'on'); set(ax,'FontSize',9,'TickLabelInterpreter','none');
exportgraphics(fig,file,'ContentType','vector');
end
