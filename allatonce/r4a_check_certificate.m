function report = r4a_check_certificate()
%R4A_CHECK_CERTIFICATE Solver-independent reference-certificate checks.
% Exercises cached native acceptance, PG fallback/backtracking, projection,
% numerical rejection and option/input failures. No MEX or Tensorlab call
% is made. These are implementation checks, not convergence experiments.
callback_count=0;
active_valuefun=@(x)0.5*sum((x-1).^2);
checks={};
max_relative_value_error=0;

% A sufficiently good already evaluated native point needs no new value.
z=2; Fz=active_valuefun(z); gz=1;
native=struct('x',1,'F',active_valuefun(1));
[ref,cert]=r4a_certify_reference(z,Fz,gz,native,@counted_value);
assert(strcmp(ref.source,'native') && cert.native_reused && ...
    cert.alpha==1 && callback_count==0 && cert.pg_objective_evals==0);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('native_value_reused_without_callback');

% Strictly positive but insufficient native progress must not be enough.
callback_count=0;
native.x=2-2^-20; native.F=active_valuefun(native.x);
assert(Fz-native.F>0);
[ref,cert]=r4a_certify_reference(z,Fz,gz,native,@counted_value);
assert(strcmp(ref.source,'projected_gradient') && ~cert.native_reused && ...
    cert.alpha==1 && callback_count==1 && cert.pg_objective_evals==1);
assert(cert.required_decrease>0 && cert.observed_decrease>0);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('small_native_decrease_uses_pg_reference');

% Fixed L=32 forces alpha=1/32. At the larger tested steps p=0,
% whose objective does not improve on z=2. At alpha=1/32, p=1.
callback_count=0;
active_valuefun=@(x)16*sum((x-1).^2);
z=2; Fz=active_valuefun(z); gz=32;
native=struct('x',2-2^-20,'F',active_valuefun(2-2^-20));
[ref,cert]=r4a_certify_reference(z,Fz,gz,native,@counted_value);
assert(strcmp(ref.source,'projected_gradient') && cert.alpha==1/32 && ...
    cert.backtracks==5 && callback_count==6 && cert.pg_objective_evals==6);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('high_curvature_backtracking');

% A subsequent independent window must restart from alpha=1, even after
% the preceding invocation used a much smaller certificate step size.
callback_count=0;
active_valuefun=@(x)0.5*sum((x-1).^2);
z=2; Fz=active_valuefun(z); gz=1;
native=struct('x',1,'F',active_valuefun(1));
[ref,cert]=r4a_certify_reference(z,Fz,gz,native,@counted_value);
assert(cert.alpha==1 && cert.backtracks==0 && callback_count==0);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('step_size_resets_each_window');

% The certificate must use a projected displacement and a nonnegative
% feasible reference, including a coordinate whose optimum is on a bound.
callback_count=0;
target=[-1;2];
active_valuefun=@(x)0.5*sum((x-target).^2);
z=[0.2;0.5]; Fz=active_valuefun(z); gz=z-target;
native=struct('x',[],'F',Inf);
[ref,cert]=r4a_certify_reference(z,Fz,gz,native,@counted_value);
assert(isequal(ref.x,[0;2]) && cert.alpha==1 && callback_count==1);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('nonnegative_projection_and_residual');

% Unavailable/nonfinite native references permit PG recovery instead of
% accidentally accepting the invalid native point or objective.
active_valuefun=@(x)0.5*sum((x-1).^2);
z=2; Fz=active_valuefun(z); gz=1;
unavailable={struct('x',[],'F',Inf), ...
    struct('x',NaN,'F',0),struct('x',1,'F',NaN)};
for j=1:numel(unavailable)
    callback_count=0;
    [ref,cert]=r4a_certify_reference(z,Fz,gz,unavailable{j},@counted_value);
    assert(strcmp(ref.source,'projected_gradient') && callback_count==1);
    verify_selected(ref,cert,z,Fz,gz,active_valuefun);
end
record('unavailable_or_nonfinite_native_reference');

% Simulate a recognized numerical objective overflow at the first PG
% trial. The helper must backtrack; the finally selected value is checked
% against the finite quadratic independently of this overflow mock.
callback_count=0;
active_valuefun=@overflow_value;
actual_valuefun=@(x)0.5*sum((x-2).^2);
z=0; Fz=actual_valuefun(z); gz=-2;
[ref,cert]=r4a_certify_reference(z,Fz,gz, ...
    struct('x',[],'F',Inf),@counted_value);
assert(strcmp(ref.source,'projected_gradient') && cert.alpha==0.5 && ...
    cert.backtracks==1 && callback_count==2 && cert.pg_objective_evals==2);
verify_selected(ref,cert,z,Fz,gz,actual_valuefun);
record('nonfinite_pg_trial_backtracks');

% Large objective offsets can make an apparent decrease unrepresentable.
% A nonzero KKT residual must NEVER be certified from F_native<=Fz or
% from a required-decrease subtraction that rounded back to Fz.
callback_count=0;
active_valuefun=@(x)1e30+0.5*sum(x.^2);
z=1; Fz=active_valuefun(z); gz=1;
expect_error(@()r4a_certify_reference(z,Fz,gz, ...
    struct('x',0,'F',active_valuefun(0)),@counted_value), ...
    'R4A:CertificateRoundoff');
assert(callback_count>1);
record('unrepresentable_decrease_is_not_certified');

% Genuine zero projected residual is distinct from the roundoff case.
callback_count=0;
active_valuefun=@(x)0.5*sum((x+1).^2);
z=0; Fz=active_valuefun(z); gz=1;
[ref,cert]=r4a_certify_reference(z,Fz,gz, ...
    struct('x',[],'F',Inf),@counted_value);
assert(cert.certified && cert.residual_norm==0 && ...
    cert.required_decrease==0 && callback_count==0);
verify_selected(ref,cert,z,Fz,gz,active_valuefun);
record('stationary_boundary_point');

valuefun=@(x)0.5*sum((x-1).^2);
missing=struct('x',1);
expect_error(@()r4a_certify_reference(2,0.5,1,missing,valuefun), ...
    'R4A:CertificateInput');
expect_error(@()r4a_certify_reference(2,0.5,1, ...
    struct('x',[1;2],'F',0),valuefun),'R4A:CertificateInput');
expect_error(@()r4a_certify_reference(-1,0.5,1, ...
    struct('x',0,'F',0),valuefun),'R4A:CertificateInput');
expect_error(@()r4a_certify_reference(2,0.5,Inf, ...
    struct('x',0,'F',0),valuefun),'R4A:CertificateInput');
expect_error(@()r4a_certify_reference(2,0.5,1, ...
    struct('x',[],'F',Inf),@(x)[0;1]),'R4A:CertificateInput'); %#ok<NASGU>
record('malformed_inputs_and_callback_result');

expect_error(@()r4a_certify_reference(2,0.5,1, ...
    struct('x',[],'F',Inf),@budget_abort),'R4A:ControlledStop');
record('callback_budget_abort_propagates');

report=struct('passed',true,'external_solvers_executed',false, ...
    'checks',{checks},'num_checks',numel(checks), ...
    'max_relative_value_error',max_relative_value_error);
fprintf('Reference-certificate checks passed: %d cases; no native solver was run.\n',numel(checks));

    function F=counted_value(x)
        callback_count=callback_count+1;
        F=active_valuefun(x);
    end

    function verify_selected(ref,cert,z0,F0,g0,truth_value)
        fields={'alpha','required_decrease','observed_decrease','backtracks', ...
            'pg_objective_evals','native_reused','residual_norm','certified'};
        assert(all(isfield(cert,fields)) && cert.certified && ...
            cert.alpha>0 && cert.alpha<=1 && all(isfinite(ref.x)) && all(ref.x>=0));
        actual_F=truth_value(ref.x);
        ef=abs(actual_F-ref.F)/max(1,abs(actual_F));
        max_relative_value_error=max(max_relative_value_error,ef);
        assert(ef<1e-12 && cert.observed_decrease>=cert.required_decrease);
        displacement=max(0,z0(:)-cert.alpha*g0(:))-z0(:);
        required=0.5*sum(displacement.^2)/cert.alpha;
        residual=norm(z0(:)-max(0,z0(:)-g0(:)));
        close_value(cert.required_decrease,required);
        close_value(cert.observed_decrease,F0-ref.F);
        close_value(cert.residual_norm,residual);
        assert(cert.native_reused==strcmp(ref.source,'native') && ...
            cert.pg_objective_evals==callback_count);
    end

    function record(name)
        checks{end+1}=name;
    end
end

function F=overflow_value(x)
if any(x>=1.5), F=Inf; else, F=0.5*sum((x-2).^2); end
end

function F=budget_abort(~) %#ok<STOUT>
error('R4A:ControlledStop','Synthetic time-budget interruption.');
end

function close_value(actual,expected)
assert(isfinite(actual) && abs(actual-expected)<=1e-12*max(1,abs(expected)), ...
    'R4A:CheckCertificate','Certificate value does not match an independent calculation.');
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=strcmp(exception.identifier,identifier);
    if ~caught, rethrow(exception); end
end
assert(caught,'R4A:CheckCertificate','Expected certificate failure was not reported.');
end
