function report = r4a_check_lbfgsb()
%R4A_CHECK_LBFGSB Native identity, live-memory, stop and error-boundary checks.
% Requires both the original lbfgsb_wrapper and separate r4a_lbfgsb_mex.
% Small deterministic quadratics only; no tensor benchmark is launched.
assert(exist('lbfgsb_wrapper','file')==3, ...
    'Build the original solver first with r4_build_lbfgsb(lbfgsb_root).');
assert(exist('r4a_lbfgsb_mex','file')==3, ...
    'Build the hook with r4a_build_lbfgsb(lbfgsb_root).');
n=12;memory=5;maxiters=15;maxcalls=2000;
x0=(1:n)'/n+1;
Q=diag(1:n)+0.1*ones(n);
b=sin((1:n)');
if ispc,nbd=int32(ones(n,1));else,nbd=int64(ones(n,1));end
[Fofficial,xofficial,taskofficial,itofficial]=lbfgsb_wrapper( ...
    memory,x0+0,zeros(n,1),inf(n,1),nbd,@quadratic,0,0,-1,maxiters,maxcalls);
[xidentity,Fidentity,gidentity,identity_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@identity);
identity_error=norm(xidentity-xofficial)/max(1,norm(xofficial));
assert(identity_error<1e-13 && abs(Fidentity-Fofficial)<1e-13*max(1,abs(Fofficial)), ...
    'The identity-hook path differs from the original native solver.');
assert(identity_stats.iterations==itofficial && identity_stats.task==taskofficial, ...
    'The identity hook changed native iteration/termination behavior.');
[~,expected_gradient]=quadratic(xidentity);
assert(norm(expected_gradient-gidentity)==0,'Final gradient is stale.');
last_hook_x=[];last_hook_F=NaN;last_hook_g=[];hook_calls=0;
[xmodified,Fmodified,gmodified,modified_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@modified);
assert(modified_stats.changed_steps==hook_calls && hook_calls>=3, ...
    'The accepted-step hook did not transform each requested native step.');
assert(modified_stats.native_updates>=2 && modified_stats.memory_pairs>=2, ...
    'Modified iterates did not retain limited-memory curvature information.');
assert(isequal(xmodified,last_hook_x) && isequal(Fmodified,last_hook_F) && ...
    isequal(gmodified,last_hook_g),'Returned state is not the final actual accepted point.');
assert(all(xmodified>=0),'The accepted factors violate nonnegativity.');
[xstopped,~,~,stopped_stats]=r4a_lbfgsb_mex( ...
    x0,memory,maxiters,maxcalls,@quadratic,@stop_at_three);
assert(stopped_stats.iterations==3 && stopped_stats.stopped_by_hook==1 && ...
    all(isfinite(xstopped)),'The accepted-point stop was not honored.');
expect_error(@()call_bad_objective(),'R4A:CheckCallbackIdentifier');
expect_error(@()call_bad_hook(),'R4A:LBFGSBFinite');
report=struct('passed',true,'identity_relative_error',identity_error, ...
    'identity_iterations',identity_stats.iterations, ...
    'modified_iterations',modified_stats.iterations, ...
    'modified_memory_pairs',modified_stats.memory_pairs, ...
    'modified_native_updates',modified_stats.native_updates, ...
    'error_identifier_preserved',true,'nonfinite_hook_rejected',true, ...
    'scope','Native gateway checks only; does not establish tensor acceleration.');
disp(report);

    function [F,g]=quadratic(x,varargin) %#ok<INUSD>
        g=Q*x+b;F=0.5*x'*(Q*x)+b'*x;
    end

    function [x,F,g,stop]=identity(x,F,g,iteration) %#ok<INUSD>
        stop=false;
    end

    function [x,F,g,stop]=modified(x,F,g,iteration) %#ok<INUSD>
        x=0.77*x+0.23*x0;
        [F,g]=quadratic(x);
        last_hook_x=x;last_hook_F=F;last_hook_g=g;
        hook_calls=hook_calls+1;stop=false;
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
