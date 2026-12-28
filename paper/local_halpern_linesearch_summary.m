function report = local_halpern_linesearch_summary(outdir,output_dir)
%LOCAL_HALPERN_LINESEARCH_SUMMARY Offline diagnostics for local protection.
% report = local_halpern_linesearch_summary(outdir)
%   outdir: class directory created by run_experiments/r4a_run_class1 with
%   halpern_local_linesearch=true. No solver, data generation or MEX is used.
%   output_dir is optional (default outdir); saved runs are never changed.
% Step-category counts/timing cover ALL recorded local block-check calls,
% including completed calls in an unfinished outer iteration. They are not
% asserted to be budget-only counts (no per-call wall times are stored).
% KKT hits and endpoint objective values use accepted records within the
% original common wall-clock budget. Missing/invalid files remain explicit.
if nargin<1 || isempty(outdir), error('Provide the completed class output directory.'); end
outdir=char(outdir);
if nargin<2 || isempty(output_dir), output_dir=outdir; end
output_dir=char(output_dir);
manifest=fullfile(outdir,'manifest.mat');
assert(isfile(manifest),'Missing manifest.mat in %s.',outdir);
M=load(manifest,'cfg');
assert(isfield(M,'cfg')&&isscalar(M.cfg),'Invalid saved experiment manifest.');
cfg=M.cfg;
req={'halpern_local_linesearch','cases','datasets','starts','methods','max_time','kkt_target'};
assert(all(isfield(cfg,req))&&isscalar(cfg.cases),'Expected local-line-search single-case manifest.');
assert(is_scalar_flag(cfg.halpern_local_linesearch)&&logical(cfg.halpern_local_linesearch),...
    'This experiment was not configured with halpern_local_linesearch=true.');
assert(~isfield(cfg,'halpern_safeguard') || ~cfg.halpern_safeguard,...
    'Local line search and periodic safeguard must not be combined.');
validateattributes(cfg.max_time,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.kkt_target,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.datasets,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.starts,{'numeric'},{'scalar','integer','positive'});
assert(isfield(cfg.cases,'id'),'No saved case ID.');
if ischar(cfg.methods), methods={cfg.methods};
elseif isstring(cfg.methods), methods=cellstr(cfg.methods(:));
else, methods=cellfun(@char,cfg.methods,'UniformOutput',false); end
methods=methods(:);
assert(~isempty(methods)&&numel(unique(methods))==numel(methods),'Invalid saved method list.');
nr=cfg.datasets*cfg.starts*numel(methods);
rows=repmat(blank_row(),nr,1);
irow=0;
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',cfg.cases.id,d,j);
        for m=1:numel(methods)
            method=methods{m};
            is_local=startsWith(method,'AHALS-H');
            if ~is_local && contains(method,'-H')
                error('Unexpected non-AHALS Halpern method in local experiment: %s',method);
            end
            fp=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
            row=blank_row(); row.problem=id; row.dataset=d; row.start=j;
            row.method=method; row.local_configured=is_local;
            if is_local
                [row.local_linesearch_mode,row.local_linesearch_decrease_fraction]=local_policy(cfg);
            end
            if isfile(fp)
                row.record_present=true;
                try
                    L=load(fp,'result');
                    assert(isfield(L,'result')&&isscalar(L.result),'Missing scalar result.');
                    r=L.result;
                    row=read_result(row,r,cfg);
                    clear L r;
                catch exception
                    row.record_state='invalid'; row.validation_error=exception.message;
                    warning('LocalLineSearch:InvalidRecord','%s: %s',fp,exception.message);
                end
            end
            irow=irow+1; rows(irow)=row;
        end
    end
end
T=struct2table(rows);
S=repmat(blank_summary(),numel(methods),1);
for m=1:numel(methods)
    method=methods{m};
    this=strcmp(T.method,method); X=T(this,:);
    local=startsWith(method,'AHALS-H');
    ok=strcmp(X.record_state,'complete');
    diag_ok=ok & X.diagnostics_valid;
    Z=X(diag_ok,:);
    q=blank_summary(); q.method=method; q.local_configured=local;
    if local
        [q.local_linesearch_mode,q.local_linesearch_decrease_fraction]=local_policy(cfg);
    end
    q.expected_runs=height(X); q.present_runs=sum(X.record_present);
    q.valid_runs=sum(ok); q.missing_runs=sum(~X.record_present);
    q.invalid_runs=sum(X.record_present & ~ok);
    q.diagnostic_runs=height(Z);
    q.kkt_hits=sum(ok&X.kkt_hit);
    q.kkt_hit_fraction_among_valid=ratio(q.kkt_hits,q.valid_runs);
    q.kkt_hit_fraction_among_expected=ratio(q.kkt_hits,q.expected_runs);
    q.median_time_to_kkt_hits=finite_median(X.time_to_kkt(ok&X.kkt_hit));
    goodfit=ok&isfinite(X.final_f_data)&X.final_f_data>=0;
    goodkkt=ok&isfinite(X.final_kkt)&X.final_kkt>=0;
    q.valid_final_f_data_runs=sum(goodfit);
    q.valid_final_kkt_runs=sum(goodkkt);
    q.budget_empty_runs=sum(ok&X.accepted_in_budget_points==0);
    q.numerical_failure_runs=sum(ok&strcmp(X.solver_status,'numerical_failure'));
    q.median_final_f_data=finite_median(X.final_f_data(goodfit));
    q.median_final_kkt=finite_median(X.final_kkt(goodkkt));
    q.median_runtime=finite_median(X.runtime(ok));
    if local && height(Z)>0
        q.total_attempts=sum(Z.attempts);
        q.total_calls=sum(Z.calls);
        q.total_alpha0=sum(Z.alpha0);
        q.total_partial=sum(Z.partial);
        q.total_full=sum(Z.full);
        q.total_numerical_fallbacks=sum(Z.numerical_fallbacks);
        q.total_no_direction=sum(Z.no_direction);
        q.alpha0_fraction=ratio(q.total_alpha0,q.total_calls);
        q.partial_fraction=ratio(q.total_partial,q.total_calls);
        q.full_fraction=ratio(q.total_full,q.total_calls);
        q.numerical_fallback_fraction=ratio(q.total_numerical_fallbacks,q.total_calls);
        q.no_direction_fraction=ratio(q.total_no_direction,q.total_calls);
        q.non_descent_alpha0_fraction=ratio(q.total_alpha0-q.total_no_direction-q.total_numerical_fallbacks,q.total_calls);
        q.total_line_search_time=sum(Z.line_search_time);
        valid_time=isfinite(Z.runtime)&Z.runtime>0;
        q.line_search_share_pooled=ratio(sum(Z.line_search_time(valid_time)),sum(Z.runtime(valid_time)));
        q.median_line_search_share=finite_median(Z.line_search_share);
    end
    S(m)=q;
end
summary=struct2table(S);
if ~isfolder(output_dir), mkdir(output_dir); end
writetable(T,fullfile(output_dir,'local_linesearch_by_run.csv'));
writetable(summary,fullfile(output_dir,'local_linesearch_summary.csv'));
report=struct('cfg',cfg,'by_run',T,'summary',summary, ...
    'policy',struct( ...
    'coverage','Expected records enumerated from the saved manifest. Missing and invalid records are explicit; valid records can include unsuccessful solvers.',...
    'alpha_counts','All completed local checks over the recorded solver execution, including partial outer iterations; alpha0/partial/full partition calls. Numerical fallback and no direction are disjoint subsets of alpha0.',...
    'timing','Line-search share = entire timed local-check work divided by recorded entire runtime; pooled share uses sums of times over valid runtimes.',...
    'endpoint','Actual accepted records at t <= original max_time; final is last recorded accepted point, not a best-so-far statistic. KKT is first qualifying timestamp.',...
    'missing','No zero-denominator fractions are reported; NaN is not a zero fraction.'));
save(fullfile(output_dir,'local_linesearch_diagnostics.mat'),'report','-v7');
fprintf('[local line search] Wrote diagnostics to %s\n',output_dir);
disp(summary(:,{'method','local_linesearch_mode','local_linesearch_decrease_fraction','valid_runs','missing_runs','invalid_runs','total_calls',...
    'alpha0_fraction','partial_fraction','full_fraction','line_search_share_pooled','kkt_hits','median_final_f_data'}));
end

function row=read_result(row,r,cfg)
need={'method','problem_id','dataset','start','details','trace','runtime'};
assert(all(isfield(r,need)),'Required run metadata missing.');
assert(strcmp(r.method,row.method)&&strcmp(r.problem_id,row.problem)&& ...
    r.dataset==row.dataset&&r.start==row.start,'Run identity differs from filename/manifest.');
if isfield(r,'class_id'), assert(r.class_id==cfg.cases.id,'Run class differs.'); end
if isfield(r,'xi') && isfield(cfg,'xi'), assert(isequaln(r.xi,cfg.xi),'Run regularization differs.'); end
assert(isstruct(r.details)&&isscalar(r.details),'Run details must be scalar struct.');
D=r.details;
if isfield(D,'halpern_local_linesearch')
    assert(is_scalar_flag(D.halpern_local_linesearch),'Invalid local-search flag.');
    assert(logical(D.halpern_local_linesearch)==row.local_configured,'Run local flag differs from manifest.');
else
    assert(~row.local_configured,'Missing local-search flag in Halpern run.');
end
if isfield(r,'halpern_local_linesearch')
    assert(is_scalar_flag(r.halpern_local_linesearch)&& ...
        logical(r.halpern_local_linesearch)==row.local_configured,'Top-level local flag inconsistent.');
end
if row.local_configured
    assert(isfield(r,'acceptance_mode')&&strcmp(r.acceptance_mode,'local_linesearch'),...
        'Expected local_linesearch acceptance mode.');
    [actual_mode,actual_theta]=local_policy(r);
    [detail_mode,detail_theta]=local_policy(D);
    assert(strcmp(actual_mode,row.local_linesearch_mode)&&strcmp(detail_mode,actual_mode)&&...
        isequaln(actual_theta,row.local_linesearch_decrease_fraction)&&isequaln(detail_theta,actual_theta),...
        'Local-search mode/theta differs from manifest.');
end
if isfield(r,'status'), row.solver_status=char(r.status); end
validateattributes(r.runtime,{'numeric'},{'scalar','real','finite','nonnegative'});
row.runtime=r.runtime;
if isfield(r,'stopping') && isfield(cfg,'stop_tolerance') && isfield(cfg,'stopping_rule')
    assert(isequaln(r.stopping.tolerance,cfg.stop_tolerance)&&strcmp(r.stopping.rule,cfg.stopping_rule),...
        'Saved stopping protocol differs from manifest.');
end
tr=r.trace;
assert(all(isfield(tr,{'t','fit','kkt_rel','is_accepted'})),'Actual accepted trace missing.');
t=tr.t(:); f=tr.fit(:); k=tr.kkt_rel(:); a=tr.is_accepted(:);
assert(numel(t)==numel(f)&&numel(t)==numel(k)&&numel(t)==numel(a),'Trace lengths differ.');
assert(all(a==0|a==1),'Invalid trace acceptance flag.');
valid=logical(a)&isfinite(t)&t>=0&t<=cfg.max_time;
row.accepted_in_budget_points=sum(valid);
hit=valid&isfinite(k)&k>=0&k<=cfg.kkt_target;
if any(hit)
    row.kkt_hit=true; row.time_to_kkt=min(t(hit));
else
    row.time_to_kkt=Inf;
end
last=find(valid,1,'last');
if ~isempty(last)
    row.last_accepted_time=t(last);
    row.final_f_data=f(last); row.final_kkt=k(last);
end
if row.local_configured
    fields={'local_linesearch_time','local_linesearch_calls','local_linesearch_alpha0',...
        'local_linesearch_partial','local_linesearch_full','local_linesearch_numerical_fallbacks',...
        'local_linesearch_no_direction','local_linesearch_alpha_trace'};
    assert(all(isfield(D,fields)),'Missing local-search diagnostics.');
    counts=[D.local_linesearch_calls,D.local_linesearch_alpha0,D.local_linesearch_partial,...
        D.local_linesearch_full,D.local_linesearch_numerical_fallbacks,D.local_linesearch_no_direction];
    assert(numel(counts)==6&&all(isfinite(counts))&&all(counts>=0)&&all(counts==fix(counts)),...
        'Local-search counts must be finite nonnegative integers.');
    row.calls=counts(1); row.alpha0=counts(2); row.partial=counts(3); row.full=counts(4);
    row.numerical_fallbacks=counts(5); row.no_direction=counts(6);
    assert(row.alpha0+row.partial+row.full==row.calls&&...
        row.numerical_fallbacks+row.no_direction<=row.alpha0,'Local-search counter identity failed.');
    if isfield(D,'local_linesearch_attempts')
        validateattributes(D.local_linesearch_attempts,{'numeric'},{'scalar','finite','integer','nonnegative'});
        row.attempts=D.local_linesearch_attempts;
        assert(row.attempts>=row.calls,'Completed call count exceeds attempts.');
    else
        row.attempts=row.calls;
    end
    A=D.local_linesearch_alpha_trace(:);
    assert(isreal(A)&&all(isnan(A)|(isfinite(A)&A>=0&A<=1)),'Invalid saved alpha trace.');
    z=A(~isnan(A));
    assert(numel(z)==row.calls&&sum(z==0)==row.alpha0&&sum(z>0&z<1)==row.partial&&sum(z==1)==row.full,...
        'Saved alpha trace disagrees with category counts.');
    validateattributes(D.local_linesearch_time,{'numeric'},{'scalar','real','finite','nonnegative'});
    row.line_search_time=D.local_linesearch_time;
    % The inner timer must be part of the outer timer. Permit only roundoff.
    assert(row.line_search_time<=row.runtime+64*eps(max(1,row.runtime)),...
        'Local-search time exceeds total measured runtime.');
    row.line_search_share=ratio(row.line_search_time,row.runtime);
    row.alpha0_fraction=ratio(row.alpha0,row.calls); row.partial_fraction=ratio(row.partial,row.calls);
    row.full_fraction=ratio(row.full,row.calls);
    row.numerical_fallback_fraction=ratio(row.numerical_fallbacks,row.calls);
    row.no_direction_fraction=ratio(row.no_direction,row.calls);
    row.non_descent_alpha0_fraction=ratio(row.alpha0-row.numerical_fallbacks-row.no_direction,row.calls);
    row.diagnostics_valid=true;
end
row.record_state='complete';
end

function r=blank_row()
r=struct('problem','','dataset',NaN,'start',NaN,'method','','local_configured',false,'local_linesearch_mode','none','local_linesearch_decrease_fraction',NaN,...
    'record_present',false,'record_state','missing','validation_error','','solver_status','',...
    'runtime',NaN,'accepted_in_budget_points',NaN,'last_accepted_time',NaN,...
    'kkt_hit',false,'time_to_kkt',NaN,'final_f_data',NaN,'final_kkt',NaN,...
    'diagnostics_valid',false,'attempts',NaN,'calls',NaN,'alpha0',NaN,'partial',NaN,'full',NaN,...
    'numerical_fallbacks',NaN,'no_direction',NaN,'alpha0_fraction',NaN,'partial_fraction',NaN,...
    'full_fraction',NaN,'numerical_fallback_fraction',NaN,'no_direction_fraction',NaN,...
    'non_descent_alpha0_fraction',NaN,'line_search_time',NaN,'line_search_share',NaN);
end

function q=blank_summary()
q=struct('method','','local_configured',false,'local_linesearch_mode','none','local_linesearch_decrease_fraction',NaN,'expected_runs',0,'present_runs',0,'valid_runs',0,...
    'missing_runs',0,'invalid_runs',0,'diagnostic_runs',0,'kkt_hits',0,...
    'kkt_hit_fraction_among_valid',NaN,'kkt_hit_fraction_among_expected',NaN,...
    'valid_final_f_data_runs',0,'valid_final_kkt_runs',0,'budget_empty_runs',0,'numerical_failure_runs',0,...
    'median_time_to_kkt_hits',NaN,'median_final_f_data',NaN,'median_final_kkt',NaN,'median_runtime',NaN,...
    'total_attempts',NaN,'total_calls',NaN,'total_alpha0',NaN,'total_partial',NaN,'total_full',NaN,...
    'total_numerical_fallbacks',NaN,'total_no_direction',NaN,...
    'alpha0_fraction',NaN,'partial_fraction',NaN,'full_fraction',NaN,...
    'numerical_fallback_fraction',NaN,'no_direction_fraction',NaN,'non_descent_alpha0_fraction',NaN,...
    'total_line_search_time',NaN,'line_search_share_pooled',NaN,'median_line_search_share',NaN);
end

function y=ratio(x,z)
y=NaN; if isfinite(z)&&z>0&&isfinite(x), y=x/z; end
end

function y=finite_median(x)
x=x(isfinite(x)); y=NaN; if ~isempty(x), y=median(x); end
end

function ok=is_scalar_flag(x)
ok=(isnumeric(x)||islogical(x))&&isscalar(x)&&isreal(x)&&any(x==[0 1]);
end

function [mode,theta]=local_policy(s)
mode='minimum'; theta=NaN;
if isfield(s,'local_linesearch_mode'), mode=char(s.local_linesearch_mode); end
assert(any(strcmp(mode,{'minimum','descent_budget'})),'Unknown local-search policy.');
if strcmp(mode,'descent_budget')
    assert(isfield(s,'local_linesearch_decrease_fraction'),'Missing descent-budget theta.');
    theta=s.local_linesearch_decrease_fraction;
    validateattributes(theta,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
end
end
