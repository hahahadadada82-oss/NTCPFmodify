function report = r4a_check_lbfgsb()
%R4A_CHECK_LBFGSB Native identity, live-memory, stop and error-boundary checks.
% Requires both the original lbfgsb_wrapper and separate r4a_lbfgsb_mex.
% Small deterministic quadratics only; no tensor benchmark is launched.
% Keep native parity, retained memory, and degenerate zero-step behavior as
% separate tests. Current memory counts can legitimately reset to zero;
% they are not cumulative counts of all previous successful updates.
assert(exist('lbfgsb_wrapper','file')==3, ...
    'Build the original solver first with r4_build_lbfgsb(lbfgsb_root).');
assert(exist('r4a_lbfgsb_mex','file')==3, ...
    'Build the hook with r4a_build_lbfgsb(lbfgsb_root).');
n=12;memory=5;maxiters=15;maxcalls=2000;
x0=(1:n)'/n+1;
Q=diag(1:n)+0.1*ones(n);
b=sin((1:n)');
if ispc,nbd=int32(ones(n,1));else,nbd=int64(ones(n,1));end
[Fofficial,xofficial,taskofficial,itofficial,callsofficial]=lbfgsb_wrapper( ...
    memory,x0+0,zeros(n,1),inf(n,1),nbd,@quadratic,0,0,-1,maxiters,maxcalls);
[xidentity,Fidentity,gidentity,identity_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@identity);
identity_error=norm(xidentity-xofficial)/max(1,norm(xofficial));
identity_objective_error=abs(Fidentity-Fofficial)/max(1,abs(Fofficial));
% Keep the strict parity gate. A generic assertion used to hide whether the
% discrepancy was a changed endpoint, native exit, or stale standard MEX.
% requirements now rebuilds the standard wrapper with initialized workspace
% matching the hook; it does not relax this tolerance or skip this fixture.
identity_diagnostics=sprintf([ ...
    'relative_x_error=%.17g; relative_F_error=%.17g; tolerance=1e-13.\n', ...
    'Standard: F=%.17g, task=%g, iterations=%g, native_calls=%g.\n', ...
    'Identity: F=%.17g, task=%g, iterations=%g, native_calls=%g.\n', ...
    'Standard MEX: %s\nHook MEX: %s\n', ...
    'Run the updated requirements to rebuild a missing/stale standard ', ...
    'workspace-initialization build; do not disable this check.'], ...
    identity_error,identity_objective_error,Fofficial,taskofficial,itofficial,callsofficial, ...
    Fidentity,identity_stats.task,identity_stats.iterations,identity_stats.internal_calls, ...
    which('lbfgsb_wrapper'),which('r4a_lbfgsb_mex'));
assert(identity_error<1e-13 && identity_objective_error<1e-13, ...
    'R4A:LBFGSBIdentity', ...
    'The identity-hook path differs from the initialized native solver.\n%s', ...
    identity_diagnostics);
assert(identity_stats.iterations==itofficial && identity_stats.task==taskofficial && ...
    identity_stats.internal_calls==callsofficial, ...
    'R4A:LBFGSBIdentityState', ...
    'The identity hook changed native iteration/termination behavior.\n%s', ...
    identity_diagnostics);
[~,expected_gradient]=quadratic(xidentity);
assert(norm(expected_gradient-gidentity)==0,'Final gradient is stale.');
% The original boundary-dominated quadratic can trigger a native memory
% refresh even WITHOUT the hook. Its fixed anchor then repeatedly maps a
% zero base point to 0.23*x0, giving zero secants that must be skipped.
% Test memory retention on a separate SPD problem with an interior optimum.
memory_Q=diag(linspace(0.1,0.8,n))+0.02*ones(n);
memory_b=-memory_Q*(0.5*ones(n,1));
last_hook_x=[];last_hook_F=NaN;last_hook_g=[];hook_calls=0;
previous_modified_x=x0;
[~,previous_modified_g]=memory_quadratic(x0);
minimum_actual_curvature=Inf;
[xmodified,Fmodified,gmodified,modified_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@memory_quadratic,@modified);
assert(modified_stats.changed_steps==hook_calls && hook_calls>=3, ...
    'The accepted-step hook did not transform each requested native step.');
assert(modified_stats.native_updates>=2 && modified_stats.memory_pairs>=2, ...
    'R4A:LBFGSBRetainedMemory', ...
    ['Interior memory test failed: task=%g, iterations=%g, native_updates=%g, ', ...
     'memory_pairs=%g, skipped_updates=%g.'], ...
    modified_stats.task,modified_stats.iterations,modified_stats.native_updates, ...
    modified_stats.memory_pairs,modified_stats.skipped_updates);
assert(isequal(xmodified,last_hook_x) && isequal(Fmodified,last_hook_F) && ...
    isequal(gmodified,last_hook_g),'Returned state is not the final actual accepted point.');
assert(all(xmodified>=0),'The accepted factors violate nonnegativity.');
% Preserve the reported failing fixture as a separate regression: repeated
% actual points must remain valid, and zero secants must not enter memory.
previous_repeated_x=x0;repeated_zero_steps=0;
last_repeated_x=[];last_repeated_F=NaN;last_repeated_g=[];
[xrepeated,Frepeated,grepeated,repeated_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@repeated_anchor);
assert(isequal(xrepeated,last_repeated_x) && isequal(Frepeated,last_repeated_F) && ...
    isequal(grepeated,last_repeated_g),'Repeated-point fixture returned a stale state.');
if repeated_zero_steps>1
    % The final accepted pair is pending until the next setulb call.
    assert(repeated_stats.skipped_updates>=repeated_zero_steps-1, ...
        'R4A:LBFGSBZeroSecant','Zero actual displacements were not skipped.');
end
[xstopped,~,~,stopped_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@stop_at_three);
assert(stopped_stats.iterations==3 && stopped_stats.stopped_by_hook==1 && ...
    all(isfinite(xstopped)),'The accepted-point stop was not honored.');
expect_error(@()call_bad_objective(),'R4A:CheckCallbackIdentifier');
expect_error(@()call_bad_hook(),'R4A:LBFGSBFinite');
report=struct('passed',true,'identity_relative_error',identity_error, ...
    'identity_objective_relative_error',identity_objective_error, ...
    'identity_iterations',identity_stats.iterations, ...
    'identity_native_calls',identity_stats.internal_calls, ...
    'official_native_calls',callsofficial, ...
    'modified_iterations',modified_stats.iterations, ...
    'modified_memory_pairs',modified_stats.memory_pairs, ...
    'modified_native_updates',modified_stats.native_updates, ...
    'minimum_actual_curvature',minimum_actual_curvature, ...
    'original_fixture_zero_steps',repeated_zero_steps, ...
    'original_fixture_skipped_updates',repeated_stats.skipped_updates, ...
    'original_fixture_final_memory_pairs',repeated_stats.memory_pairs, ...
    'error_identifier_preserved',true,'nonfinite_hook_rejected',true, ...
    'scope','Native gateway checks only; does not establish tensor acceleration.');
disp(report);

    function [F,g]=quadratic(x,varargin) %#ok<INUSD>
        g=Q*x+b;F=0.5*x'*(Q*x)+b'*x;
    end

    function [F,g]=memory_quadratic(x)
        g=memory_Q*x+memory_b;
        F=0.5*x'*(memory_Q*x)+memory_b'*x;
    end

    function [x,F,g,stop]=identity(x,F,g,iteration) %#ok<INUSD>
        stop=false;
    end

    function [x,F,g,stop]=modified(x,F,g,iteration) %#ok<INUSD>
        x=0.77*x+0.23*x0;
        [F,g]=memory_quadratic(x);
        s=x-previous_modified_x; y=g-previous_modified_g;
        curvature=s'*y;
        assert(isfinite(curvature) && curvature>0, ...
            'R4A:LBFGSBMemoryFixture','The memory fixture must produce nonzero positive-curvature secants.');
        minimum_actual_curvature=min(minimum_actual_curvature,curvature);
        previous_modified_x=x;previous_modified_g=g;
        last_hook_x=x;last_hook_F=F;last_hook_g=g;
        hook_calls=hook_calls+1;stop=false;
    end

    function [x,F,g,stop]=repeated_anchor(x,F,g,iteration) %#ok<INUSD>
        x=0.77*x+0.23*x0;
        [F,g]=quadratic(x);
        repeated_zero_steps=repeated_zero_steps+double(isequal(x,previous_repeated_x));
        previous_repeated_x=x;
        last_repeated_x=x;last_repeated_F=F;last_repeated_g=g;
        stop=false;
    end

    function [x,F,g,stop]=stop_at_three(x,F,g,iteration)
        stop=iteration>=3;
    end

    function [F,g]=bad_objective(x) %#ok<INUSD,STOUT>
        error('R4A:CheckCallbackIdentifier','Intentional callback propagation test.');
    end

    function [x,F,g,stop]=bad_hook(x,F,g,iteration) %#ok<INUSD>
        x(1)=NaN;stop=false;
    end

    function call_bad_objective()
        [~,~,~,~]=r4a_lbfgsb_mex(x0,memory,maxiters,maxcalls,@bad_objective,@identity);
    end

    function call_bad_hook()
        [~,~,~,~]=r4a_lbfgsb_mex(x0,memory,maxiters,maxcalls,@quadratic,@bad_hook);
    end
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=strcmp(exception.identifier,identifier);
    if ~caught,rethrow(exception);end
end
assert(caught,'Expected error %s was not raised.',identifier);
end
