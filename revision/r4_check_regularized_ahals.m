function report = r4_check_regularized_ahals()
%R4_CHECK_REGULARIZED_AHALS Independent checks for the clarified ridge target.
% Checks the exact nonnegative ridge coordinate solution, backward-compatible
% five-input calls, and the configurable relative norm threshold (default .1).
% Closed-form minimizers and a direct residual gradient supply the oracles;
% no measured inner-loop sweep count or whole-block exactness is presumed.
root=r4_setup();
filename=fullfile(root,'ncpd_algos','BCD_blkUpdt.m');
resolved=which('BCD_blkUpdt');
assert(strcmpi(strrep(resolved,'\','/'),strrep(filename,'\','/')), ...
    'A different BCD_blkUpdt shadows the current project kernel.');
assert(nargout('BCD_blkUpdt')==1, ...
    'The AHALS kernel must retain its single factor output.');

% min_{a>=0} (2+.5)*a^2/2-3*a has the exact minimizer 3/2.5=1.2,
% independently of the starting value. The old damped step would give 3.2.
scalar_answer=BCD_blkUpdt(0.5,10,2,3,1);
assert(abs(scalar_answer-1.2)<1e-12, ...
    'The positive-xi coordinate update did not return the ridge minimizer 1.2.');
stationary_answer=BCD_blkUpdt(0.5,1.2,2,3,1);
assert(abs(stationary_answer-1.2)<1e-12, ...
    'An exact ridge coordinate minimizer was moved away from its optimum.');

% A constrained optimum can have an exactly zero column. No positive
% perturbation may revive it after the coordinate minimization.
boundary_answer=BCD_blkUpdt(0.5,[1,2],eye(2),[0,3],1);
assert(boundary_answer(1)==0 && abs(boundary_answer(2)-2)<1e-12, ...
    'The zero ridge-coordinate minimizer was revived or the other coordinate changed.');

% The unregularized quadratic has minimizer [1,1]. From [.8,1.1],
% Gauss-Seidel changes shrink in norm by 1/4 per sweep. Its first two
% iterates are [.95,1.025] and [.9875,1.00625]. The second norm change is
% 1/4 of the first, so the paper's norm-ratio .1 test must continue. The
% third norm change is 1/16 of the first, and it must stop at sweep three.
% The previous squared-ratio .1 rule incorrectly stopped at sweep two.
Q=[1,0.5;0.5,1]; P=[1.5,1.5];
threshold_answer=BCD_blkUpdt(0,[0.8,1.1],Q,P,20);
assert(norm(threshold_answer-[0.996875,1.0015625],Inf)<1e-12, ...
    'The paper norm-ratio stopping criterion must stop at sweep three.');
explicit_default=BCD_blkUpdt(0,[0.8,1.1],Q,P,20,0.1);
assert(isequal(threshold_answer,explicit_default), ...
    'The five-input call must retain the explicit norm-ratio default 0.1.');
% The closed-form error after sweep m is [-.05,.025]/4^(m-1).
% For tolerance .01, sweep four has relative change 1/64>.01 and
% sweep five has 1/256<.01. This catches ignored or unsquared tolerances.
strict_answer=BCD_blkUpdt(0,[0.8,1.1],Q,P,20,0.01);
strict_expected=[1,1]+[-0.05,0.025]/4^4;
assert(norm(strict_answer-strict_expected,Inf)<1e-12 && ...
    norm(strict_answer-threshold_answer,Inf)>1e-4, ...
    'The configurable norm-ratio 0.01 must stop at its analytical fifth iterate.');
% The caller's cap is separate from the dynamic stopping rule: with a cap
% of two this example returns its second iterate before the norm test passes.
capped_answer=BCD_blkUpdt(0,[0.8,1.1],Q,P,2);
assert(norm(capped_answer-[0.9875,1.00625],Inf)<1e-12, ...
    'The AHALS inner iteration cap was not respected.');
strict_capped=BCD_blkUpdt(0,[0.8,1.1],Q,P,4,0.01);
assert(norm(strict_capped-([1,1]+[-0.05,0.025]/4^3),Inf)<1e-12, ...
    'The inner scan cap must remain independent of a stricter norm ratio.');
zero_tolerance=BCD_blkUpdt(0,[0.8,1.1],Q,P,4,0);
one_tolerance=BCD_blkUpdt(0,[0.8,1.1],Q,P,20,1);
assert(isequal(zero_tolerance,strict_capped) && ...
    norm(one_tolerance-[0.95,1.025],Inf)<1e-12, ...
    'Tolerance zero must respect the cap, while tolerance one stops after one sweep.');
invalid_tolerances={-0.01,1.01,Inf,NaN,1i,[0.1,0.01],'0.01'};
for j=1:numel(invalid_tolerances)
    rejected=false;
    try
        BCD_blkUpdt(0,[0.8,1.1],Q,P,20,invalid_tolerances{j});
    catch exception
        if ~strcmp(exception.identifier,'BCD_blkUpdt:InnerTolerance'), rethrow(exception); end
        rejected=true;
    end
    assert(rejected,'The AHALS kernel accepted an invalid norm-ratio tolerance.');
end

% A coupled, nonnegative data example with a known active-set solution.
% For F(A)=||M-A*K'||^2/2 + .5*||A||^2/2, the Hessian is
% [2.5,1;1,2.5] and A*=[1,0] has gradient [0,.5], hence is the unique
% constrained minimizer. Direct residuals avoid duplicating the kernel's
% normal-equation arithmetic in the validation calculation.
K=[1,0;1,1;0,1]; M=[2.5,0,0.5]; xi=0.5; initial=[0.2,2];
coupled_answer=BCD_blkUpdt(xi,initial,K'*K,M*K,20);
assert(norm(coupled_answer-[1,0],Inf)<1e-12, ...
    'The coupled positive-xi example did not reach its known constrained minimizer.');
residual=coupled_answer*K'-M;
gradient=residual*K+xi*coupled_answer;
kkt_residual=norm(min(coupled_answer,gradient),'fro');
assert(all(coupled_answer>=0) && kkt_residual<1e-12, ...
    'The coupled ridge answer failed the independently evaluated nonnegative KKT conditions.');
initial_residual=initial*K'-M;
initial_objective=0.5*sum(initial_residual(:).^2)+0.5*xi*sum(initial(:).^2);
final_objective=0.5*sum(residual(:).^2)+0.5*xi*sum(coupled_answer(:).^2);
assert(abs(initial_objective-7.2)<1e-12 && abs(final_objective-2)<1e-12 && ...
    final_objective<=initial_objective, ...
    'The coupled example disagrees with the exact regularized objective values.');

% A zero design column at xi=0 is a genuinely flat coordinate. Its value
% need not be unique, but handling it must not introduce 0/0 or infeasibility.
flat_answer=BCD_blkUpdt(0,[3,4],diag([0,1]),[0,2],20);
assert(all(isfinite(flat_answer)) && all(flat_answer>=0) && abs(flat_answer(2)-2)<1e-12, ...
    'The xi=0 flat-coordinate case produced an invalid value.');

report=struct('passed',true,'objective','half_squared_data_fit_plus_ridge', ...
    'scalar_answer',scalar_answer,'ridge_optimum_preserved',true, ...
    'boundary_answer',boundary_answer,'boundary_zero_preserved',true, ...
    'threshold_answer',threshold_answer,'paper_norm_change_rule',true, ...
    'explicit_default_preserved',true,'configurable_norm_ratio',true, ...
    'strict_tolerance',0.01,'strict_answer',strict_answer, ...
    'invalid_tolerances_rejected',numel(invalid_tolerances), ...
    'capped_answer',capped_answer,'inner_cap_preserved',true, ...
    'coupled_answer',coupled_answer,'coupled_kkt_residual',kkt_residual, ...
    'coupled_initial_objective',initial_objective,'coupled_final_objective',final_objective, ...
    'flat_answer',flat_answer,'five_input_one_output_interface',true, ...
    'optional_sixth_tolerance_input',true);
end
