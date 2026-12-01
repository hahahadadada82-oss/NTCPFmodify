function report=r4a_check_gn_hook()
%R4A_CHECK_GN_HOOK Check native parity and changed-point GN state handling.
% Uses a two-variable bound-constrained Rosenbrock least-squares problem.
% This is an adapter regression check, not evidence of CP acceleration.
r4_dependencies({'GN'},true);
incoming_path=path;
path_guard=onCleanup(@()path(incoming_path)); %#ok<NASGU>
root=fileparts(which('nlsb_gndl')); addpath(genpath(root),'-begin');
build=r4a_build_gn(root); engine=str2func(build.entry_point);
x0=[0.5;2]; lower=zeros(2,1); upper=inf(2,1);
opts=struct('MaxIter',8,'TolFun',0,'TolX',0,'TolAbs',0, ...
    'Display',0,'CGMaxIter',10,'CGTol',1e-10,'PlaneSearch',false);
callbacks=struct('JHF',@gradient,'JHJx',@product);
[native_x,native]=nlsb_gndl(@objective,callbacks,lower,upper,x0,opts);
[off_x,off]=engine(@objective,callbacks,lower,upper,x0,opts);
assert(isequaln(native_x,off_x) && isequaln(native.fval,off.fval) && ...
    isequaln(native.delta,off.delta) && isequaln(native.rho,off.rho), ...
    'R4A:GNParity','Disabling the hook changed the native GN trajectory.');
identity_calls=0;
callbacks.R4AcceptedStep=@identity_hook;
[identity_x,identity]=engine(@objective,callbacks,lower,upper,x0,opts);
assert(isequaln(native_x,identity_x) && isequaln(native.fval,identity.fval) && ...
    isequaln(native.delta,identity.delta) && isequaln(native.rho,identity.rho), ...
    'R4A:GNIdentityParity','The identity hook changed the native GN trajectory.');
assert(identity_calls>0,'R4A:GNNoHook','The generated GN hook was not invoked.');
expected=x0; changed_calls=0; checked_gradients=0;
callbacks.JHF=@checked_gradient; callbacks.R4AcceptedStep=@changed_hook;
[changed_x,changed]=engine(@objective,callbacks,lower,upper,x0,opts);
assert(changed_calls>=2 && checked_gradients>=2 && isequal(changed_x,expected), ...
    'R4A:GNChangedState','A changed hook did not preserve consistent outer GN state.');
assert(abs(objective(changed_x)-changed.fval(end))<=64*eps*max(1,changed.fval(end)), ...
    'R4A:GNChangedObjective','Native output objective is stale after the hook.');
report=struct('passed',true,'hook_off_native_parity',true, ...
    'identity_hook_native_parity',true,'identity_calls',identity_calls, ...
    'changed_calls',changed_calls,'checked_gradients',checked_gradients, ...
    'build',build);

    function value=objective(x)
        residual=[10*(x(2)-x(1)^2);1-x(1)];
        value=0.5*sum(residual.^2);
    end

    function g=gradient(x)
        residual=[10*(x(2)-x(1)^2);1-x(1)];
        J=[-20*x(1),10;-1,0]; g=J.'*residual;
    end

    function y=product(x,v)
        J=[-20*x(1),10;-1,0]; y=J.'*(J*v);
    end

    function [actual,value,is_changed]=identity_hook(~,base,value,~)
        actual=base; is_changed=false; identity_calls=identity_calls+1;
    end

    function g=checked_gradient(x)
        assert(isequal(x,expected),'R4A:GNStaleLinearization', ...
            'Native GN requested its gradient at a stale pre-Halpern point.');
        checked_gradients=checked_gradients+1; g=gradient(x);
    end

    function [actual,value,is_changed]=changed_hook(old,base,~,~)
        assert(isequal(old,expected),'R4A:GNStaleCommit','Stale native current point.');
        actual=max(0,0.9*base+0.1*x0); value=objective(actual);
        is_changed=~isequal(actual,base); expected=actual;
        changed_calls=changed_calls+1;
    end
end
