function results = rr2_classify_coil20(outdir)
%RR2_CLASSIFY_COIL20 Paired transductive classification of saved CP features.
% Requires completed rr2_run_observed results and Statistics/ML Toolbox.
% Fixed linear SVM ECOC options replace unspecified defaults; no test tuning.
required={'cvpartition','templateSVM','fitcecoc','boxplot'};
for j=1:numel(required)
    assert(~isempty(which(required{j})),'Missing classification function %s.',required{j});
end
M=load(fullfile(outdir,'manifest.mat'),'cfg','labels','metadata');
cfg=rr2_resolve_methods(M.cfg); labels=M.labels(:);
[method_styles,method_specs]=rr2_method_styles(cfg.methods,cfg.history);
assert(cfg.cases.rank==20 && numel(labels)==1440 && numel(unique(labels))==20, ...
    'This driver is for the original rank-20 COIL-20 task.');
for j=1:cfg.starts
    for k=1:numel(cfg.methods)
        filename=runfile(j,cfg.methods{k});
        assert(exist(filename,'file')==2,'Complete the paired decomposition batch first: %s',filename);
    end
end
fractions=[0.7,0.3]; rows=struct([]); count=0;
partitions=cell(numel(fractions),cfg.starts);
predictions=cell(numel(fractions),cfg.starts,numel(cfg.methods));
classifier=struct('kernel','linear','box_constraint',1, ...
    'standardize',true,'coding','onevsone','training_fractions',fractions, ...
    'protocol','Transductive features; training-only learner standardization; no hyperparameter tuning');
for f=1:numel(fractions)
    for j=1:cfg.starts
        split_seed=cfg.seed+900000+1000*f+j;
        rng(split_seed,'twister');
        partition=cvpartition(labels,'HoldOut',1-fractions(f));
        train_idx=training(partition); test_idx=test(partition);
        partitions{f,j}=struct('train',train_idx,'test',test_idx,'seed',split_seed);
        for k=1:numel(cfg.methods)
            method=cfg.methods{k};
            stored=load(runfile(j,method),'result'); r=stored.result;
            saved_spec=rr2_result_method(r,cfg);
            assert(strcmp(saved_spec.id,method),'Saved result and requested method disagree.');
            features=r.factors{3};
            assert(isequal(size(features),[1440,20]) && all(isfinite(features(:))));
            learner=templateSVM('KernelFunction','linear', ...
                'Standardize',true,'BoxConstraint',1);
            classifier_seed=split_seed+500000;
            rng(classifier_seed,'twister');
            timer=tic;
            model=fitcecoc(features(train_idx,:),labels(train_idx),'Learners',learner,'Coding','onevsone');
            training_time=toc(timer);
            timer=tic; predicted=predict(model,features(test_idx,:)); prediction_time=toc(timer);
            predictions{f,j,k}=predicted;
            count=count+1;
            row.start=j; row.method=method; row.training_fraction=fractions(f);
            row.method_family=saved_spec.family; row.method_history=saved_spec.history;
            row.method_canonical_id=saved_spec.canonical_id;
            row.split_seed=split_seed; row.classifier_seed=classifier_seed;
            row.n_train=sum(train_idx); row.n_test=sum(test_idx);
            row.accuracy=mean(predicted==labels(test_idx));
            row.decomposition_seconds=r.runtime; row.classifier_training_seconds=training_time;
            row.prediction_seconds=prediction_time;
            row.total_seconds=r.runtime+training_time+prediction_time;
            row.f_data=r.metrics.fit; row.F_xi=r.metrics.objective;
            row.relative_residual=r.metrics.relerr; row.kkt_relative=r.metrics.kkt_rel;
            rows(count)=row; %#ok<AGROW>
        end
    end
end
results=struct2table(rows);
writetable(results,fullfile(outdir,'coil20_classification_by_trial.csv'));
save(fullfile(outdir,'coil20_classification.mat'),'results','classifier','partitions','predictions','cfg','method_specs');
fig=figure('Color','w','Visible','off','Units','centimeters','Position',[2,2,19,19]);
for f=1:numel(fractions)
    ax=subplot(2,1,f); data=NaN(cfg.starts,numel(cfg.methods));
    for k=1:numel(cfg.methods)
        mask=results.training_fraction==fractions(f) & strcmp(results.method,cfg.methods{k});
        sub=results(mask,:); [~,order]=sort(sub.start); data(:,k)=100*sub.accuracy(order);
    end
    colors=vertcat(method_styles.color);
    boxplot(ax,data,'Labels',{method_styles.label},'Colors',colors); hold(ax,'on');
    for k=1:numel(cfg.methods)
        plot(ax,k+linspace(-0.05,0.05,cfg.starts),data(:,k),'LineStyle','none', ...
            'Marker',method_styles(k).marker,'MarkerSize',3.5,'Color',method_styles(k).color);
    end
    ylabel(ax,'Classification accuracy (%)');
    title(ax,sprintf('%.0f%% training; %d paired repetitions',100*fractions(f),cfg.starts));
    grid(ax,'on'); set(ax,'FontSize',9.5,'TickLabelInterpreter','none'); xtickangle(ax,45);
end
exportgraphics(fig,fullfile(outdir,'coil20_classification.pdf'),'ContentType','vector'); close(fig);

    function filename=runfile(j,method)
        id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
        filename=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
    end
end
