function report = r4a_plot_median(outdir,selected_methods,dataset,options)
%R4A_PLOT_MEDIAN Plot actual representative median runs chosen by terminal fit.
% This is a read-only solver-data operation: no optimizer, MEX, factor
% reconstruction, new initial point or interpolated synthetic run is used.
% All requested methods must have saved results for every start of the same
% selected instance. Failures remain represented by their last actual point.
% Invalid/no-in-budget endpoints rank as Inf, rather than disappearing.
if nargin<4, options=struct; end
r4a_setup();
assert(nargin>=3 && ~isempty(selected_methods),'R4U:MedianSelection', ...
    'Explicitly select methods and one dataset after reviewing the tau plots.');
assert(isstruct(options) && isscalar(options) && ...
    all(ismember(fieldnames(options),{'axis','output_dir'})), ...
    'R4U:MedianOptions','Only axis and output_dir are supported.');
if ~isfield(options,'axis'), options.axis='time'; end
if ~isfield(options,'output_dir'), options.output_dir=''; end
axis_mode=lower(char(options.axis));
assert(isrow(axis_mode) && any(strcmp(axis_mode,{'time','iteration','both'})), ...
    'R4U:MedianAxis','Use time, iteration or both.');
validateattributes(dataset,{'numeric'},{'real','finite','scalar','integer','positive'});
manifest_file=fullfile(outdir,'manifest.mat');
saved=load(manifest_file,'cfg'); cfg=saved.cfg;
assert(numel(cfg.cases)==1 && dataset<=cfg.datasets,'R4U:MedianDataset', ...
    'Select one available dataset from a single-case batch.');
assert(isfinite(cfg.max_time) && cfg.max_time>0 && cfg.starts>=1);
if ischar(selected_methods) || isstring(selected_methods), selected_methods=cellstr(selected_methods); end
assert(iscell(selected_methods) && isvector(selected_methods) && ~isempty(selected_methods));
selected_methods=reshape(selected_methods,1,[]);
canonical=cell(size(cfg.methods));
for k=1:numel(canonical), spec=r4a_method_spec(cfg.methods{k}); canonical{k}=spec.id; end
methods=cell(size(selected_methods)); source_methods=methods;
for k=1:numel(methods)
    spec=r4a_method_spec(selected_methods{k}); methods{k}=spec.id;
    match=find(strcmp(canonical,spec.id));
    assert(isscalar(match),'R4U:MedianSelection', ...
        'Selected method %s is absent or ambiguous in the source manifest.',spec.id);
    source_methods{k}=cfg.methods{match};
end
assert(numel(unique(methods))==numel(methods),'R4U:MedianSelection','Do not repeat a selected method.');
rows=repmat(endpoint_template(),numel(methods)*cfg.starts,1);
histories=cell(numel(methods),cfg.starts);
shared_starts=cell(1,cfg.starts);
normY2=NaN; row_number=0;
class_id=cfg.cases.id;
fprintf('[median] Dataset %d; %d shared starts; explicit methods: %s\n', ...
    dataset,cfg.starts,strjoin(methods,', '));
for k=1:numel(methods)
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',class_id,dataset,j);
        filename=fullfile(outdir,'runs',[id,'_',regexprep(source_methods{k},'[^a-zA-Z0-9]','_'),'.mat']);
        assert(isfile(filename),'R4U:MedianIncomplete', ...
            'Missing selected paired run %s. Finish these starts before drawing the median comparison.',filename);
        loaded=load(filename,'result'); r=loaded.result;
        assert(strcmp(r.problem_id,id) && strcmp(r.method,source_methods{k}) && ...
            r.class_id==class_id && r.dataset==dataset && r.start==j, ...
            'R4U:MedianIdentity','Saved run identity does not match its expected pair.');
        assert(isfield(r,'U0') && r.xi==cfg.xi && isfield(r,'stopping') && ...
            strcmp(r.stopping.rule,cfg.stopping_rule) && r.stopping.tolerance==cfg.stop_tolerance, ...
            'R4U:MedianProtocol','Saved initialization/objective/stopping policy differs from its manifest.');
        if isempty(shared_starts{j}), shared_starts{j}=r.U0;
        else
            assert(isequaln(shared_starts{j},r.U0),'R4U:MedianPairing', ...
                'Methods did not use identical factors for initialization %d.',j);
        end
        if isfield(r,'normY2')
            run_norm=r.normY2;
        else
            if isnan(normY2)
                instance=r4a_load_instance(fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',class_id,dataset)));
                normY2=sum(double(instance.Y(:)).^2); clear instance;
            end
            run_norm=normY2;
        end
        assert(isnumeric(run_norm) && isscalar(run_norm) && isfinite(run_norm) && run_norm>=0, ...
            'R4U:MedianNorm','The observation norm must be finite and nonnegative.');
        if isnan(normY2), normY2=run_norm; end
        assert(abs(run_norm-normY2)<=256*eps(max([1,run_norm,normY2])), ...
            'R4U:MedianNorm','Selected methods refer to different observation norms.');
        assert(all(isfield(r.trace,{'t','iter','fit','kkt_rel','is_accepted'})), ...
            'R4U:MedianTrace','Saved online scalar traces are required.');
        trace=r.trace;
        t=trace.t(:); iterations=trace.iter(:); f=trace.fit(:); kkt=trace.kkt_rel(:);
        accepted=trace.is_accepted(:);
        assert(numel(t)==numel(iterations) && numel(t)==numel(f) && ...
            numel(t)==numel(kkt) && numel(t)==numel(accepted) && ...
            all(isfinite(t)) && all(t>=0) && all(diff(t)>=0) && ...
            all(isfinite(iterations)) && all(iterations>=0) && ...
            all(iterations==fix(iterations)) && all(diff(iterations)>=0), ...
            'R4U:MedianTrace','Trace lengths/order/iteration metadata are invalid.');
        take=accepted==1 & t<=cfg.max_time;
        residual=relative_residual(f(take),normY2);
        histories{k,j}=struct('t',t(take),'iter',iterations(take), ...
            'f_data',f(take),'relative_residual',residual,'kkt',kkt(take));
        row=endpoint_template(); row_number=row_number+1;
        row.method=methods{k}; row.source_method=source_methods{k};
        row.dataset=dataset; row.start=j; row.problem=id; row.status=r.status;
        row.runtime=r.runtime; row.recorded_points=sum(take);
        row.time_to_kkt=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
        row.kkt_success=isfinite(row.time_to_kkt);
        last=find(take,1,'last');
        if ~isempty(last)
            row.last_time=t(last); row.last_iteration=iterations(last);
            row.f_data=f(last); row.kkt=kkt(last);
            row.relative_residual=relative_residual(f(last),normY2);
            row.valid_endpoint=isfinite(row.f_data) && row.f_data>=0;
        end
        row.source_file=filename; row.source_sha256=rr2_file_sha256(filename);
        rows(row_number)=row;
        clear loaded r;
    end
end
endpoints=struct2table(rows);
selections=struct([]); summaries=struct([]); curves=cell(1,numel(methods));
for k=1:numel(methods)
    group=endpoints(strcmp(endpoints.method,methods{k}),:);
    scores=group.f_data; scores(~group.valid_endpoint)=Inf;
    [~,order]=sortrows([scores,group.start],[1,2]);
    central=unique([floor((height(group)+1)/2),ceil((height(group)+1)/2)]);
    candidates=order(central);
    central_valid=all(group.valid_endpoint(candidates));
    [~,which_start]=min(group.start(candidates)); chosen=candidates(which_start);
    pick=struct('method',methods{k},'dataset',dataset,'selected_start',NaN, ...
        'source_file','','source_sha256','','f_data',NaN,'kkt',NaN, ...
        'relative_residual',NaN,'last_time',NaN,'last_iteration',NaN, ...
        'status','','plotted',false,'selection_rule','central terminal-fit rank; smaller start ID breaks even-count tie');
    if central_valid
        pick.selected_start=group.start(chosen); pick.source_file=group.source_file{chosen};
        pick.source_sha256=group.source_sha256{chosen}; pick.f_data=group.f_data(chosen);
        pick.kkt=group.kkt(chosen); pick.relative_residual=group.relative_residual(chosen);
        pick.last_time=group.last_time(chosen); pick.last_iteration=group.last_iteration(chosen);
        pick.status=group.status{chosen}; pick.plotted=true;
        curves{k}=histories{k,pick.selected_start};
    else
        pick.status='median_endpoint_unavailable';
        warning('R4U:MedianUnavailable', ...
            '%s has no valid finite endpoint at its median rank; no curve is fabricated.',methods{k});
    end
    q=quartiles(group.f_data(group.valid_endpoint));
    summary=struct('method',methods{k},'dataset',dataset,'starts',height(group), ...
        'valid_endpoints',sum(group.valid_endpoint),'invalid_endpoints',sum(~group.valid_endpoint), ...
        'kkt_success_count',sum(group.kkt_success),'f_data_finite_q25',q(1), ...
        'f_data_finite_median',q(2),'f_data_finite_q75',q(3), ...
        'selected_start',pick.selected_start,'representative_available',pick.plotted);
    if isempty(selections), selections=pick; summaries=summary;
    else, selections(end+1,1)=pick; summaries(end+1,1)=summary; end %#ok<AGROW>
end
selection=struct2table(selections); endpoint_summary=struct2table(summaries);
if isempty(options.output_dir)
    fingerprint=short_hash([strjoin(methods,'|'),'|',axis_mode]);
    plotdir=fullfile(outdir,'median',sprintf('d%03d',dataset),fingerprint);
else
    plotdir=char(options.output_dir);
end
if ~isfolder(plotdir), mkdir(plotdir); end
writetable(selection,fullfile(plotdir,'selected_runs.csv'));
writetable(endpoints,fullfile(plotdir,'all_starts_endpoints.csv'));
writetable(endpoint_summary,fullfile(plotdir,'endpoint_summary.csv'));
axes_requested={axis_mode};
if strcmp(axis_mode,'both'), axes_requested={'time','iteration'}; end
figures=cell(size(axes_requested)); display_floors=struct;
for a=1:numel(axes_requested)
    [figures{a},floors]=plot_curves(curves,methods,selection,cfg,dataset,plotdir,axes_requested{a});
    display_floors.(axes_requested{a})=floors;
end
policy=struct('method_selection','Explicit user list only; no method is selected from tau automatically.', ...
    'run_selection',['Sort every saved start by last in-budget accepted-point unregularized fit. ', ...
    'Invalid/no-in-budget endpoints rank as Inf. Choose the central run; ', ...
    'for an even count use the smaller start ID of the two central runs.'], ...
    'interpretation','Each curve is one actual run. It is not a pointwise median, best run, or certified optimum.', ...
    'censoring','Only actual accepted records with t<=the saved common max_time are shown; no extrapolation after stopping.', ...
    'summary','Finite endpoint quartiles are labeled finite-only; invalid endpoints and all-start success counts are separately reported.', ...
    'metrics','Unregularized half-squared residual; sqrt(2*f_data/normY2); online regularized KKT.', ...
    'iteration_axis','An outer iteration has method-specific computational cost.', ...
    'zero_display','Raw zeros remain zero in CSV/MAT; log panels use the saved positive display floor.');
report=struct('source_directory',outdir,'output_directory',plotdir,'dataset',dataset, ...
    'methods',{methods},'selection',selection,'endpoints',endpoints,'endpoint_summary',endpoint_summary, ...
    'curves',{curves},'figures',{figures},'policy',policy,'display_floors',display_floors, ...
    'source_manifest_sha256',rr2_file_sha256(manifest_file),'normY2',normY2,'max_time',cfg.max_time);
save(fullfile(plotdir,'median_curves.mat'),'report','cfg','-v7');
fprintf('[median] Saved actual representative curves and selected start IDs to %s\n',plotdir);
end

function row=endpoint_template()
row=struct('method','','source_method','','dataset',NaN,'start',NaN,'problem','', ...
    'status','','runtime',NaN,'recorded_points',0,'last_time',NaN,'last_iteration',NaN, ...
    'f_data',NaN,'relative_residual',NaN,'kkt',NaN,'valid_endpoint',false, ...
    'time_to_kkt',Inf,'kkt_success',false,'source_file','','source_sha256','');
end

function value=relative_residual(f,normY2)
value=NaN(size(f)); valid=isfinite(f) & f>=0;
if normY2>0
    value(valid)=sqrt(2*f(valid)/normY2);
else
    value(valid & f==0)=0; value(valid & f>0)=Inf;
end
end

function q=quartiles(x)
x=sort(x(isfinite(x))); q=NaN(1,3);
if isempty(x), return; end
probabilities=[0.25,0.5,0.75];
for k=1:3
    location=1+(numel(x)-1)*probabilities(k); lo=floor(location); hi=ceil(location);
    q(k)=x(lo)+(location-lo)*(x(hi)-x(lo));
end
end

function hash=short_hash(value)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(unicode2native(value,'UTF-8')),'int8'));
bytes=typecast(digest.digest(),'uint8');
hash=lower(reshape(dec2hex(bytes,2).',1,[])); hash=hash(1:12);
end

function [filename,floors]=plot_curves(curves,methods,selection,cfg,dataset,plotdir,axis_name)
fields={'f_data','relative_residual','kkt'};
labels={'Unregularized data fit (half-squared residual)', ...
    'Relative reconstruction residual','Online regularized KKT residual'};
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2,2,24,28]);
guard=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
floors=struct;
for p=1:3
    ax=nexttile(layout); hold(ax,'on'); positive=[];
    for k=1:numel(curves)
        if isempty(curves{k}), continue; end
        v=curves{k}.(fields{p}); positive=[positive;v(isfinite(v) & v>0)]; %#ok<AGROW>
    end
    floorvalue=1e-16;
    if ~isempty(positive), floorvalue=max(realmin,min(positive)/10); end
    floors.(fields{p})=floorvalue;
    for k=1:numel(methods)
        if isempty(curves{k}), continue; end
        h=curves{k}; x=h.t;
        if strcmp(axis_name,'iteration'), x=h.iter; end
        y=h.(fields{p}); y(~isfinite(y) | y<0)=NaN;
        display_y=y; finite=isfinite(y);
        display_y(finite)=max(y(finite),floorvalue);
        style=median_style(methods{k});
        label=sprintf('%s (start %d)',methods{k},selection.selected_start(k));
        markers=unique(round(linspace(1,numel(x),min(10,numel(x)))));
        plot(ax,x,display_y,'Color',style.color,'LineStyle',style.line_style, ...
            'Marker',style.marker,'MarkerIndices',markers,'MarkerSize',4, ...
            'LineWidth',1.5,'DisplayName',label);
        if ~isempty(x) && isfinite(y(end))
            plot(ax,x(end),max(y(end),floorvalue),'s','Color',style.color, ...
                'MarkerFaceColor',style.color,'MarkerSize',5,'HandleVisibility','off');
        end
    end
    set(ax,'YScale','log','FontSize',10); grid(ax,'on'); ylabel(ax,labels{p});
    if strcmp(axis_name,'time')
        xlabel(ax,'Solver elapsed time (s)'); xlim(ax,[0,cfg.max_time]);
    else
        xlabel(ax,'Recorded outer iteration (method-specific work)');
    end
    if p==3
        yline(ax,cfg.kkt_target,':','Common KKT target','HandleVisibility','off');
        legend(ax,'show','Location','southoutside','Interpreter','none', ...
            'NumColumns',min(3,numel(methods)),'FontSize',9);
    end
end
title(layout,sprintf('Dataset %d: actual median runs; square marks the final saved point',dataset));
filename=fullfile(plotdir,['median_',axis_name,'.pdf']);
exportgraphics(fig,filename,'ContentType','vector');
end

function style=median_style(method)
spec=r4a_method_spec(method);
if spec.is_halpern
    style=r4_method_style(spec.halpern_method);
    switch spec.base_method
        case 'AHALS', style.marker='o';
        case 'GN', style.marker='^';
        case 'L-BFGS-B', style.marker='d';
    end
else
    style=r4_method_style(spec.id);
end
end
