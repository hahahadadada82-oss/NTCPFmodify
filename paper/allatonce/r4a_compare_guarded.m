function report = r4a_compare_guarded(on_dir,off_dir,outdir)
%R4A_COMPARE_GUARDED Paired on/off ablation with exact input verification.
% No solver is run. Only common Halpern configurations enter this report.
% The ratio t_on/t_off uses jointly successful pairs; failure counts remain
% explicit. All finite endpoint objectives, including failed runs, are kept.
r4a_setup();
if nargin<3 || isempty(outdir), outdir=fullfile(on_dir,'guard_comparison'); end
on=load(fullfile(on_dir,'manifest.mat')); off=load(fullfile(off_dir,'manifest.mat'));
assert(isfield(on.cfg,'halpern_safeguard') && on.cfg.halpern_safeguard && ...
    isfield(off.cfg,'halpern_safeguard') && ~off.cfg.halpern_safeguard, ...
    'R4A:GuardCompareMode','Supply guarded results first and unchecked results second.');
same_protocol(on,off);
Qon=read_quality(on_dir); Qoff=read_quality(off_dir);
common=intersect(on.cfg.methods,off.cfg.methods,'stable');
keep=false(size(common));
for k=1:numel(common), spec=r4a_method_spec(common{k}); keep(k)=spec.is_halpern; end
methods=common(keep);
assert(~isempty(methods),'R4A:GuardCompareMethods','No common Halpern method was found.');
pairs=repmat(pair_template(),0,1);
for k=1:numel(methods)
    a=Qon(strcmp(Qon.method,methods{k}),:); b=Qoff(strcmp(Qoff.method,methods{k}),:);
    [ids,ia,ib]=intersect(a.problem,b.problem,'stable');
    a=a(ia,:); b=b(ib,:);
    for j=1:numel(ids)
        row=pair_template(); row.problem=char(ids{j}); row.method=methods{k};
        row.dataset=a.dataset(j); row.start=a.start(j);
        assert(row.dataset==b.dataset(j) && row.start==b.start(j), ...
            'R4A:GuardComparePair','Pair identifiers do not match their dataset/start metadata.');
        row.on_kkt_success=logical(a.kkt_success(j)); row.off_kkt_success=logical(b.kkt_success(j));
        row.on_time_to_kkt=a.time_to_kkt(j); row.off_time_to_kkt=b.time_to_kkt(j);
        row.both_success=row.on_kkt_success && row.off_kkt_success;
        if row.both_success
            if row.on_time_to_kkt==0 && row.off_time_to_kkt==0
                row.time_ratio_on_over_off=1;
            else
                row.time_ratio_on_over_off=row.on_time_to_kkt/row.off_time_to_kkt;
            end
        end
        row.on_f_data=a.f_data_last_within_budget(j);
        row.off_f_data=b.f_data_last_within_budget(j);
        row.f_data_difference_on_minus_off=row.on_f_data-row.off_f_data;
        row.on_factor_direction_error=metric(a,j,'factor_direction_error');
        row.off_factor_direction_error=metric(b,j,'factor_direction_error');
        row.factor_direction_difference_on_minus_off= ...
            row.on_factor_direction_error-row.off_factor_direction_error;
        row.on_factor_weight_error=metric(a,j,'factor_weight_error');
        row.off_factor_weight_error=metric(b,j,'factor_weight_error');
        pairs(end+1,1)=row; %#ok<AGROW>
    end
end
pairs=struct2table(pairs);
assert(~isempty(pairs),'R4A:GuardComparePairs','No completed common paired problem was found.');
% Checking actual arrays avoids assuming equal seeds imply equal inputs.
validate_inputs(on_dir,off_dir,pairs);
if ~isfolder(outdir), mkdir(outdir); end
writetable(pairs,fullfile(outdir,'guard_comparison_by_run.csv'));
rows=repmat(summary_template(),numel(methods),1);
for k=1:numel(methods)
    p=pairs(strcmp(pairs.method,methods{k}),:); row=summary_template();
    row.method=methods{k}; row.pairs=height(p);
    row.on_success=sum(p.on_kkt_success); row.off_success=sum(p.off_kkt_success);
    row.both_success=sum(p.both_success);
    row.on_only_success=sum(p.on_kkt_success & ~p.off_kkt_success);
    row.off_only_success=sum(~p.on_kkt_success & p.off_kkt_success);
    row.neither_success=sum(~p.on_kkt_success & ~p.off_kkt_success);
    good=isfinite(p.time_ratio_on_over_off) & p.time_ratio_on_over_off>0;
    row.finite_time_ratio_pairs=sum(good);
    q=percentiles(p.time_ratio_on_over_off(good),[0.25,0.5,0.75]);
    row.time_ratio_q25=q(1); row.time_ratio_median=q(2); row.time_ratio_q75=q(3);
    q=percentiles(p.f_data_difference_on_minus_off,[0.25,0.5,0.75]);
    row.finite_f_data_pairs=sum(isfinite(p.f_data_difference_on_minus_off));
    row.f_data_difference_q25=q(1); row.f_data_difference_median=q(2);
    row.f_data_difference_q75=q(3);
    q=percentiles(p.factor_direction_difference_on_minus_off,[0.5]);
    row.finite_factor_direction_pairs=sum(isfinite(p.factor_direction_difference_on_minus_off));
    row.factor_direction_difference_median=q(1);
    rows(k)=row;
end
summary=struct2table(rows);
writetable(summary,fullfile(outdir,'guard_comparison_summary.csv'));
plot_ratios(pairs,methods,outdir);
report=struct('pairs',pairs,'summary',summary,'on_directory',on_dir, ...
    'off_directory',off_dir,'output_directory',outdir, ...
    'same_actual_inputs_verified',true, ...
    'time_policy','t_on/t_off only for jointly KKT-successful pairs; >1 means guarded is slower.', ...
    'quality_policy','Raw unregularized fit at each run''s last in-budget actual point, including unsuccessful runs.', ...
    'interpretation','No inference about rarity or an unchecked convergence theorem is made.');
save(fullfile(outdir,'guard_comparison.mat'),'report','-v7');
end

function same_protocol(on,off)
assert(isfield(on,'source_signature') && isfield(off,'source_signature') && ...
    strcmp(on.source_signature,off.source_signature), ...
    'R4A:GuardCompareSource','Guarded/unchecked results use different or unknown source versions.');
fields={'xi','normalize_data','seed','max_time','max_iters','stop_tolerance', ...
    'kkt_target','stopping_rule','inner_iters','inner_tolerance','lbfgs_memory', ...
    'max_total_iters','cg_max_iters','cg_tol'};
for k=1:numel(fields)
    field=fields{k};
    assert(isfield(on.cfg,field) && isfield(off.cfg,field) && ...
        isequaln(on.cfg.(field),off.cfg.(field)), ...
        'R4A:GuardCompareProtocol','Guarded/unchecked setting differs: %s.',field);
end
left_delta=[]; right_delta=[];
if isfield(on.cfg,'gn_delta'), left_delta=on.cfg.gn_delta; end
if isfield(off.cfg,'gn_delta'), right_delta=off.cfg.gn_delta; end
assert(isequaln(left_delta,right_delta),'R4A:GuardCompareProtocol', ...
    'Guarded/unchecked initial GN trust-region radii differ.');
fields={'dims','rank','kind','collinearity','zero_fraction','noise_levels','noise_distribution'};
for k=1:numel(fields)
    field=fields{k};
    assert(isfield(on.cfg.cases,field) && isfield(off.cfg.cases,field) && ...
        isequaln(on.cfg.cases.(field),off.cfg.cases.(field)), ...
        'R4A:GuardCompareData','Guarded/unchecked data setting differs: %s.',field);
end
assert(strcmp(r4_collinearity_mode(on.cfg.cases),r4_collinearity_mode(off.cfg.cases)), ...
    'R4A:GuardCompareData','Column-cosine definitions differ.');
end

function quality=read_quality(folder)
path=fullfile(folder,'allatonce_analysis.mat');
if ~isfile(path)
    report=r4a_analyze(folder);
else
    saved=load(path,'report'); report=saved.report;
end
quality=report.quality;
end

function validate_inputs(a,b,pairs)
datasets=unique(pairs.dataset);
for k=1:numel(datasets)
    file=sprintf('c01_d%03d.mat',datasets(k));
    left=r4a_load_instance(fullfile(a,'instances',file));
    right=r4a_load_instance(fullfile(b,'instances',file));
    assert(isfield(left,'Y') && isfield(right,'Y') && isequaln(left.Y,right.Y), ...
        'R4A:GuardCompareTensor','Actual tensors differ in dataset %d.',datasets(k));
    assert(isfield(left,'Utrue') && isfield(right,'Utrue') && isequaln(left.Utrue,right.Utrue), ...
        'R4A:GuardCompareTruth','Ground-truth factors differ in dataset %d.',datasets(k));
    clear left right;
end
ids=unique(pairs.problem);
for k=1:numel(ids)
    left=load_initial(a,ids{k}); right=load_initial(b,ids{k});
    assert(isequaln(left,right),'R4A:GuardCompareInitial', ...
        'Actual initial factors differ for %s.',ids{k});
end
end

function U=load_initial(folder,id)
path=fullfile(folder,'initials',[id,'.mat']);
if isfile(path)
    loaded=load(path,'U0'); U=loaded.U0; return;
end
files=dir(fullfile(folder,'runs',[id,'_*.mat']));
files=files(~contains({files.name},'.partial.'));
assert(~isempty(files),'R4A:GuardCompareInitial','No saved initial factors for %s.',id);
[~,order]=sort({files.name}); loaded=load(fullfile(files(order(1)).folder,files(order(1)).name),'result');
assert(isfield(loaded.result,'U0'),'R4A:GuardCompareInitial','Missing exact U0 for %s.',id);
U=loaded.result.U0;
end

function value=metric(tab,index,name)
value=NaN;
if ismember(name,tab.Properties.VariableNames), value=tab.(name)(index); end
end

function row=pair_template()
row=struct('problem','','dataset',NaN,'start',NaN,'method','', ...
    'on_kkt_success',false,'off_kkt_success',false,'both_success',false, ...
    'on_time_to_kkt',Inf,'off_time_to_kkt',Inf,'time_ratio_on_over_off',NaN, ...
    'on_f_data',NaN,'off_f_data',NaN,'f_data_difference_on_minus_off',NaN, ...
    'on_factor_direction_error',NaN,'off_factor_direction_error',NaN, ...
    'factor_direction_difference_on_minus_off',NaN, ...
    'on_factor_weight_error',NaN,'off_factor_weight_error',NaN);
end

function row=summary_template()
row=struct('method','','pairs',0,'on_success',0,'off_success',0, ...
    'both_success',0,'on_only_success',0,'off_only_success',0,'neither_success',0, ...
    'finite_time_ratio_pairs',0,'time_ratio_q25',NaN,'time_ratio_median',NaN, ...
    'time_ratio_q75',NaN,'finite_f_data_pairs',0,'f_data_difference_q25',NaN, ...
    'f_data_difference_median',NaN,'f_data_difference_q75',NaN, ...
    'finite_factor_direction_pairs',0,'factor_direction_difference_median',NaN);
end

function plot_ratios(pairs,methods,outdir)
fig=figure('Visible','off','Color','w','Units','centimeters', ...
    'Position',[2,2,25,max(12,5+0.6*numel(methods))]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); labels=cell(size(methods)); colors=lines(numel(methods));
for k=1:numel(methods)
    p=pairs(strcmp(pairs.method,methods{k}),:);
    good=isfinite(p.time_ratio_on_over_off) & p.time_ratio_on_over_off>0;
    values=p.time_ratio_on_over_off(good);
    labels{k}=sprintf('%s  [joint successes %d/%d]',methods{k},sum(p.both_success),height(p));
    if isempty(values), continue; end
    offsets=linspace(-0.15,0.15,numel(values)).';
    scatter(ax,values,k+offsets,18,colors(k,:),'filled','MarkerFaceAlpha',0.5);
    q=percentiles(values,[0.25,0.5,0.75]);
    plot(ax,q([1,3]),[k,k],'-','Color',colors(k,:),'LineWidth',3);
    plot(ax,q(2),k,'ko','MarkerFaceColor','w');
end
xline(ax,1,'k:'); set(ax,'XScale','log','YDir','reverse','YTick',1:numel(methods), ...
    'YTickLabel',labels,'TickLabelInterpreter','none','FontSize',9);
ylim(ax,[0.5,numel(methods)+0.5]); grid(ax,'on');
xlabel(ax,'Time to KKT: guarded / unchecked (>1 means guarded takes longer)');
title(ax,'Paired safeguard overhead and trajectory effect; failures reported in CSV','FontSize',10);
exportgraphics(fig,fullfile(outdir,'guard_comparison_time_ratio.pdf'),'ContentType','vector');
end

function values=percentiles(x,probabilities)
x=sort(x(isfinite(x))); values=NaN(size(probabilities));
if isempty(x), return; end
for j=1:numel(probabilities)
    at=1+(numel(x)-1)*probabilities(j); lo=floor(at); hi=ceil(at);
    values(j)=x(lo)+(at-lo)*(x(hi)-x(lo));
end
end
