function [results,summary] = r4u_classify_real_coil20(outdir,options)
%R4U_CLASSIFY_REAL_COIL20 Paired transductive linear-SVM evaluation.
% Run after r4u_run_real has completed the rank-20 COIL-20 batch.
%   [results,summary] = r4u_classify_real_coil20(outdir)
%   options.methods: subsets of the methods saved in manifest (default all)
%   options.train_fractions: default [0.7 0.3]
% Uses the actual last in-budget factor tuple, regardless of KKT success.
% All unlabeled images enter the CP model; only SVM training sees training
% labels. This is transductive representation classification, not an
% inductive unseen-image generalization experiment.
if nargin<2 || isempty(options), options=struct(); end
assert(isstruct(options) && isscalar(options),'Supply a scalar options struct.');
assert(all(ismember(fieldnames(options),{'methods','train_fractions'})), ...
    'Unknown option: use methods and/or train_fractions.');
need={'cvpartition','templateSVM','fitcecoc','boxplot'};
for i=1:numel(need)
    assert(~isempty(which(need{i})), ...
        'COIL-20 classification requires Statistics and Machine Learning Toolbox: missing %s.',need{i});
end
M=load(fullfile(outdir,'manifest.mat'),'cfg','labels');
assert(all(isfield(M,{'cfg','labels'})),'The manifest must contain cfg and labels.');
cfg=M.cfg; labels=double(M.labels(:)); methods=cfg.methods;
if isfield(options,'methods') && ~isempty(options.methods), methods=options.methods; end
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
assert(iscellstr(methods) && ~isempty(methods),'methods must be a nonempty list of method names.');
methods=methods(:).';
assert(numel(methods)==numel(unique(methods)) && all(ismember(methods,cfg.methods)), ...
    'Select unique methods from the saved manifest, without renaming them.');
fractions=[0.7 0.3];
if isfield(options,'train_fractions') && ~isempty(options.train_fractions)
    fractions=double(options.train_fractions(:).');
end
assert(isreal(fractions) && all(isfinite(fractions)) && all(fractions>0 & fractions<1) && ...
    numel(fractions)==numel(unique(fractions)),'Specify distinct training fractions in (0,1).');
assert(cfg.datasets==1 && cfg.cases.rank==20 && isequal(double(cfg.cases.dims(:).'),[128 128 1440]), ...
    'The archived COIL-20 classification task uses one 128x128x1440 tensor and CP rank 20.');
assert(numel(labels)==1440 && isequal(unique(labels),(1:20).') && ...
    all(accumarray(labels,1,[20 1])==72),'Expected 20 classes, 72 samples per class.');
assert(isfinite(cfg.max_time) && cfg.max_time>0,'A finite common decomposition budget is required.');
for f=1:numel(fractions)
    assert(72*fractions(f)>=1 && 72*(1-fractions(f))>=1, ...
        'The split must retain train and test examples from each class.');
end

% Complete paired starts are required. No missing result is declared a failure.
for j=1:cfg.starts
    for k=1:numel(methods)
        filename=runfile(j,methods{k});
        assert(isfile(filename),'Complete the requested paired batch first: %s',filename);
    end
end
r4a_setup();
saved_rng=rng;
cleanup=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
nf=numel(fractions); nm=numel(methods); ns=cfg.starts;
partitions=cell(nf,ns);
predictions=cell(nf,ns,nm);
classifier=struct('kernel','linear','box_constraint',1,'standardize',true, ...
    'coding','onevsone','training_fractions',fractions, ...
    'protocol',['Transductive: factorize all unlabeled images; ', ...
    'train-only SVM standardization, fixed paired stratified splits; no hyperparameter tuning'], ...
    'feature_source','Third-mode factor of actual last accepted in-budget decomposition point');
row0=struct('start',0,'method','','training_fraction',0,'split_seed',0, ...
    'classifier_seed',0,'n_train',0,'n_test',0,'accuracy',NaN, ...
    'feature_valid',false,'classification_valid',false,'classification_status','', ...
    'solver_status','','kkt_reached_within_budget',false, ...
    'endpoint_source','','endpoint_seconds',NaN,'endpoint_iteration',NaN, ...
    'decomposition_seconds',NaN,'classifier_training_seconds',NaN, ...
    'prediction_seconds',NaN,'total_seconds',NaN,'f_data',NaN,'F_xi',NaN, ...
    'kkt_relative',NaN,'relative_residual',NaN);
rows=repmat(row0,nf*nm*ns,1);
count=0;
for j=1:ns
    % Fix the split before examining any solver endpoint; all methods share it.
    for f=1:nf
        split_seed=cfg.seed+900000+1000*f+j;
        rng(split_seed,'twister');
        part=cvpartition(labels,'HoldOut',1-fractions(f));
        train_idx=training(part); test_idx=test(part);
        assert(numel(unique(labels(train_idx)))==20 && ...
            numel(unique(labels(test_idx)))==20,'A class vanished from a stratified split.');
        partitions{f,j}=struct('train',train_idx,'test',test_idx,'seed',split_seed);
    end
    shared_U0={};
    for k=1:nm
        method=methods{k}; stored=load(runfile(j,method),'result'); r=stored.result;
        assert(strcmp(r.method,method) && r.start==j && r.dataset==1 && ...
            r.class_id==cfg.cases.id,'Run file identity does not match its manifest.');
        assert(isfield(r,'U0'),'Run is missing paired initial factors.');
        if k==1, shared_U0=r.U0;
        else, assert(isequaln(shared_U0,r.U0),'Paired methods used different starting factors at start %d.',j); end
        [ep,source]=endpoint(r);
        feature_valid=ep.valid;
        features=[];
        if feature_valid
            assert(iscell(ep.factors)&&numel(ep.factors)==3,'Endpoint should contain three factors.');
            for n=1:3
                A=ep.factors{n};
                feature_valid=feature_valid && isnumeric(A) && isreal(A) && ...
                    isequal(size(A),[cfg.cases.dims(n),20]) && ...
                    all(isfinite(A(:))) && all(A(:)>=0);
            end
            if feature_valid, features=double(ep.factors{3}); end
        end
        [hit_time,~]=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
        for f=1:nf
            count=count+1; row=row0;
            split=partitions{f,j}; train_idx=split.train; test_idx=split.test;
            row.start=j; row.method=method; row.training_fraction=fractions(f);
            row.split_seed=split.seed; row.classifier_seed=split.seed+500000;
            row.n_train=nnz(train_idx); row.n_test=nnz(test_idx);
            row.solver_status=char(r.status);
            row.kkt_reached_within_budget=isfinite(hit_time);
            row.decomposition_seconds=r.runtime;
            row.feature_valid=feature_valid; row.endpoint_source=source;
            if feature_valid
                row.endpoint_seconds=ep.time; row.endpoint_iteration=ep.iteration;
                row.f_data=ep.fit; row.F_xi=ep.F; row.kkt_relative=ep.kkt_rel;
                if isfield(r,'normY2') && isfinite(r.normY2) && r.normY2>0
                    row.relative_residual=sqrt(2*ep.fit/r.normY2);
                end
                learner=templateSVM('KernelFunction','linear', ...
                    'Standardize',true,'BoxConstraint',1);
                rng(row.classifier_seed,'twister');
                % Fitting/prediction errors are reported separately from
                % solver status and KKT misses. Never fill them with zero.
                try
                    clock=tic;
                    model=fitcecoc(features(train_idx,:),labels(train_idx), ...
                        'Learners',learner,'Coding','onevsone');
                    row.classifier_training_seconds=toc(clock);
                    clock=tic; predicted=predict(model,features(test_idx,:));
                    row.prediction_seconds=toc(clock);
                    assert(numel(predicted)==row.n_test && all(isfinite(predicted)), ...
                        'Classifier returned invalid predictions.');
                    predictions{f,j,k}=predicted;
                    row.accuracy=mean(predicted(:)==labels(test_idx));
                    row.classification_valid=true;
                    row.classification_status='success';
                    row.total_seconds=row.decomposition_seconds+row.classifier_training_seconds+row.prediction_seconds;
                catch ME
                    row.classification_status=['classifier_error: ',ME.identifier];
                    warning('R4U:ClassifierError','%s start %d, trained %.2f%%: %s', ...
                        method,j,100*fractions(f),ME.message);
                end
            else
                row.classification_status='no_valid_in_budget_features';
            end
            rows(count)=row;
        end
        fprintf('[COIL20] start %d/%d | %s | features valid=%d | KKT reached=%d\n', ...
            j,ns,method,feature_valid,isfinite(hit_time));
        clear stored r ep
    end
end
results=struct2table(rows);
writetable(results,fullfile(outdir,'coil20_classification_by_trial.csv'));

% Explicit counts: all valid features, classifier errors, and the common
% complete-valid paired subset. Missing/invalid accuracies remain NaN.
s0=struct('training_fraction',NaN,'method','','trials',ns, ...
    'valid_feature_trials',0,'valid_accuracy_trials',0,'kkt_success_count',0, ...
    'mean_accuracy_percent',NaN,'median_accuracy_percent',NaN, ...
    'q1_accuracy_percent',NaN,'q3_accuracy_percent',NaN, ...
    'std_accuracy_percent',NaN,'common_valid_paired_trials',0, ...
    'common_valid_mean_accuracy_percent',NaN);
summary_rows=repmat(s0,nf*nm,1); irow=0;
acc=NaN(ns,nm,nf);
for f=1:nf
    for k=1:nm
        mask=results.training_fraction==fractions(f) & strcmp(results.method,methods{k});
        sub=results(mask,:); [~,order]=sort(sub.start); sub=sub(order,:);
        acc(:,k,f)=100*sub.accuracy;
    end
    common=all(isfinite(acc(:,:,f)),2);
    for k=1:nm
        irow=irow+1; item=s0;
        mask=results.training_fraction==fractions(f) & strcmp(results.method,methods{k});
        sub=results(mask,:);
        item.training_fraction=fractions(f); item.method=methods{k};
        item.valid_feature_trials=nnz(sub.feature_valid);
        item.valid_accuracy_trials=nnz(sub.classification_valid);
        item.kkt_success_count=nnz(sub.kkt_reached_within_budget);
        x=acc(:,k,f); x=x(isfinite(x));
        if ~isempty(x)
            item.mean_accuracy_percent=mean(x);
            item.median_accuracy_percent=median(x);
            quart=prctile(x,[25 75]);
            item.q1_accuracy_percent=quart(1);
            item.q3_accuracy_percent=quart(2);
            item.std_accuracy_percent=std(x);
        end
        item.common_valid_paired_trials=nnz(common);
        if any(common), item.common_valid_mean_accuracy_percent=mean(acc(common,k,f)); end
        summary_rows(irow)=item;
    end
end
summary=struct2table(summary_rows);
writetable(summary,fullfile(outdir,'coil20_classification_summary.csv'));
save(fullfile(outdir,'coil20_classification.mat'), ...
    'results','summary','classifier','partitions','predictions','cfg','methods','labels','-v7');
fig=figure('Color','w','Visible','off','Units','centimeters', ...
    'Position',[2,2,max(19,nm*1.25),max(10,8*nf)]);
fig_cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,nf,1,'TileSpacing','compact','Padding','compact');
palette=lines(nm);
shortnames=strrep(methods,'AHALS-','');
for f=1:nf
    ax=nexttile(layout);
    x=acc(:,:,f);
    % boxplot only for methods with finite accuracy; retain the full x-axis.
    nonempty=any(isfinite(x),1);
    if any(nonempty)
        positions=find(nonempty);
        boxplot(ax,x(:,nonempty),'Positions',positions,'Labels',shortnames(nonempty), ...
            'Colors',palette(nonempty,:),'Symbol','');
        hold(ax,'on');
        for k=1:nm
            value=x(:,k); good=isfinite(value); jj=find(good);
            jitter=0.06*sin(1.9*jj);
            plot(ax,k+jitter,value(good),'o','MarkerSize',3, ...
                'MarkerEdgeColor',palette(k,:),'LineStyle','none');
        end
    else
        text(ax,(nm+1)/2,50,'No valid classification values','HorizontalAlignment','center');
    end
    xlim(ax,[0.5 nm+0.5]); xticks(ax,1:nm);
    labels_with_counts=cell(1,nm);
    for k=1:nm
        labels_with_counts{k}=sprintf('%s (%d/%d)',shortnames{k},nnz(isfinite(x(:,k))),ns);
    end
    xticklabels(ax,labels_with_counts); xtickangle(ax,25);
    ylabel(ax,'Classification accuracy (%)');
    title(ax,sprintf('%.0f%% training; %d paired starts',100*fractions(f),ns));
    grid(ax,'on'); set(ax,'FontSize',9,'TickLabelInterpreter','none');
end
exportgraphics(fig,fullfile(outdir,'coil20_classification.pdf'),'ContentType','vector');
fprintf('Saved COIL-20 classification by-trial and summary CSV, MAT, and PDF to %s\n',outdir);

    function filename=runfile(j,method)
        id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
        key=regexprep(method,'[^a-zA-Z0-9]','_');
        filename=fullfile(outdir,'runs',[id,'_',key,'.mat']);
    end
    function [ep,source]=endpoint(r)
        % Current solver records one actual in-budget tuple even if it
        % later returns a terminal state after the deadline. Never classify
        % a late tuple or infer missing factors from scalar trajectories.
        if isfield(r,'budget_endpoint')
            ep=r.budget_endpoint; source='last_in_budget';
            assert(all(isfield(ep,{'valid','factors','time','iteration','fit','F','kkt_rel'})), ...
                'Malformed budget_endpoint.');
            ep.valid=ep.valid && isfinite(ep.time) && ep.time>=0 && ...
                ep.time<=cfg.max_time && isfinite(ep.fit) && ep.fit>=0 && ...
                isfinite(ep.F) && ep.F>=0 && isfinite(ep.kkt_rel) && ep.kkt_rel>=0;
        else
            error('R4U:BudgetEndpoint', ...
                'This result lacks the current solver budget_endpoint; use the current real-data workflow.');
        end
    end
end
