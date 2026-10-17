function [check_record,U_oldproj,V_oldproj,W_oldproj,out] = HalpernBCD(Y,r,check,opt)
% HalpernBCD with a periodic exact-BCD-reference safeguard.
%
% This replaces the original per-block sliding-window checks. Theoretical
% guarantee: assuming exact reference block solves and well-defined feasible
% Halpern candidates, accumulation points of accepted checkpoints are
% coordinate-wise minima of the regularized objective.
%
% Inputs retain the interface of the supplied HalpernBCD.m.
%   check = 0 : original unsafeguarded acceleration
%   check = 1 : periodic checkpoint safeguard
%   opt.check_interval : positive integer, default 5 (paper's stated period)
% No new continuously tuned acceleration parameter is introduced.
%
% The code uses the user's existing ini, dim_norm_mode, kr, objfun_regu,
% BCD_blkUpdt and halpernstep functions.
%
% IMPORTANT: BCD_blkUpdt is a FINITE-ITERATION AHALS routine. The exact
% block-minimization assumption is an idealization for the proof, not an
% exact numerical property of this implementation.

if nargin < 3 || isempty(check), check = 0; end
if nargin < 4 || isempty(opt), opt = struct(); end

if isfield(opt,'check_interval') && ~isempty(opt.check_interval)
    check_interval = opt.check_interval;
else
    check_interval = 5;
end
if ~isscalar(check_interval) || ~isfinite(check_interval) || ...
        check_interval < 1 || check_interval ~= floor(check_interval)
    error('opt.check_interval must be a positive integer.');
end

clock_start = tic;
[U_old,V_old,W_old,timemax,itermax,inneritermax,stepmethod,modify, ...
    projchoose,epsilon,isStore,Ustore,Vstore,Wstore,xi] = ini(opt,r);

U0 = max(U_old,0);
V0 = max(V_old,0);
W0 = max(W_old,0);
U_oldproj = U0;
V_oldproj = V0;
W_oldproj = W0;
U_old_im = U0;
V_old_im = V0;
W_old_im = W0;

[normY2,Y_mode] = dim_norm_mode(Y);

% The first accepted checkpoint is the initial feasible point.
Z_U = U0;
Z_V = V0;
Z_W = W0;
F_checkpoint = ntcpf_regobjective(normY2,Y_mode, ...
            Z_U,Z_V,Z_W,xi);
f0 = F_checkpoint - 0.5*xi*(norm(U0,'fro')^2 + ...
    norm(V0,'fro')^2 + norm(W0,'fro')^2);
t0 = toc(clock_start);

% 0 = accelerated endpoint accepted, 1 = reference sweep selected.
% Exactly ONE entry per checkpoint, not one per tensor factor.
check_record = zeros(1,0);
checkpoint_iters = zeros(1,0);
checkpoint_obj = zeros(1,0);
reference_obj = zeros(1,0);
reference_failures = 0;
partial_interval_discarded = false;

f = zeros(1,itermax);
fregu = zeros(1,itermax);
t = zeros(1,itermax);
rela_f = zeros(1,max(itermax-1,0));
min_iter = 5;
last_completed = 0;

for i = 1:itermax
    if toc(clock_start) >= timemax
        break;
    end

    % Save the previous accepted/unchecked outer iterate for diagnostics.
    U_before = U_oldproj;
    V_before = V_oldproj;
    W_before = W_oldproj;

    % -------- Block U (identical Halpern construction to supplied code) --
    Qu = (V_oldproj'*V_oldproj).*(W_oldproj'*W_oldproj);
    Pu = ntcpf_mode_rhs(1,Y_mode, ...
        U_oldproj,V_oldproj,W_oldproj);
    U_new_im = BCD_blkUpdt(xi,U_oldproj,Qu,Pu,inneritermax);
    [beta,U_newproj] = halpernstep(i,U0,U_old_im,U_oldproj, ...
        U_new_im,stepmethod,modify,projchoose);
    U_newproj = max(0,(1-beta)*U_newproj + beta*U0);

    % -------- Block V ----------------------------------------------------
    Qv = (U_newproj'*U_newproj).*(W_oldproj'*W_oldproj);
    Pv = ntcpf_mode_rhs(2,Y_mode, ...
        U_newproj,V_oldproj,W_oldproj);
    V_new_im = BCD_blkUpdt(xi,V_oldproj,Qv,Pv,inneritermax);
    [beta,V_newproj] = halpernstep(i,V0,V_old_im,V_oldproj, ...
        V_new_im,stepmethod,modify,projchoose);
    V_newproj = max(0,(1-beta)*V_newproj + beta*V0);

    % -------- Block W ----------------------------------------------------
    Qw = (U_newproj'*U_newproj).*(V_newproj'*V_newproj);
    Pw = ntcpf_mode_rhs(3,Y_mode, ...
        U_newproj,V_newproj,W_oldproj);
    W_new_im = BCD_blkUpdt(xi,W_oldproj,Qw,Pw,inneritermax);
    [beta,W_newproj] = halpernstep(i,W0,W_old_im,W_oldproj, ...
        W_new_im,stepmethod,modify,projchoose);
    W_newproj = max(0,(1-beta)*W_newproj + beta*W0);

    % -------- Periodic checkpoint, AFTER all three block updates --------
    % Include a final partial interval when an iteration/time cap is hit.
    checkpoint_due = check == 1 && ...
        (mod(i,check_interval)==0 || i==itermax || ...
         toc(clock_start)>=timemax);

    if checkpoint_due
        F_candidate = ntcpf_regobjective(normY2,Y_mode, ...
            U_newproj,V_newproj,W_newproj,xi);

        % CRITICAL: reference sweep starts from the PREVIOUS CHECKPOINT,
        % NOT from the just-computed Halpern candidate.
        [B_U,B_V,B_W] = BCD_reference_sweep(Y_mode, ...
            Z_U,Z_V,Z_W,xi,inneritermax);
        F_reference = ntcpf_regobjective(normY2,Y_mode, ...
            B_U,B_V,B_W,xi);

        if ~isfinite(F_reference)
            error('Reference BCD sweep returned a nonfinite objective.');
        end
        if F_reference > F_checkpoint
            % Finite AHALS iterations or floating-point errors can violate
            % descent. Keep the previous checkpoint, but do NOT regard
            % this as a verified instance of the exact-reference theorem.
            warning('HalpernBCD:ReferenceNotDescending', ...
                'Reference sweep increased F. Retaining last checkpoint.');
            reference_failures = reference_failures + 1;
            U_newproj = Z_U;
            V_newproj = Z_V;
            W_newproj = Z_W;
            U_new_im = Z_U;
            V_new_im = Z_V;
            W_new_im = Z_W;
            F_reference = F_checkpoint;
            rolled_back = 1;
        elseif isfinite(F_candidate) && ...
                2*F_candidate <= F_checkpoint + F_reference
            rolled_back = 0;
        else
            % Restore the entire reference BCD sweep, not one block.
            U_newproj = B_U;
            V_newproj = B_V;
            W_newproj = B_W;
            U_new_im = B_U;
            V_new_im = B_V;
            W_new_im = B_W;
            rolled_back = 1;
        end

        % Commit the newly accepted checkpoint for the next interval.
        Z_U = U_newproj;
        Z_V = V_newproj;
        Z_W = W_newproj;
        F_checkpoint = ntcpf_regobjective(normY2,Y_mode, ...
            Z_U,Z_V,Z_W,xi);
        check_record(end+1) = rolled_back;
        checkpoint_iters(end+1) = i;
        checkpoint_obj(end+1) = F_checkpoint;
        reference_obj(end+1) = F_reference;
    end

    % Bookkeeping uses the ACTUALLY accepted endpoint after rollback.
    current_F = ntcpf_regobjective(normY2,Y_mode, ...
            U_newproj,V_newproj,W_newproj,xi);
    pen = 0.5*xi*(norm(U_newproj,'fro')^2 + ...
        norm(V_newproj,'fro')^2 + norm(W_newproj,'fro')^2);
    f(i) = current_F - pen;
    fregu(i) = current_F;
    t(i) = toc(clock_start);
    if i > 1 && isfinite(fregu(i-1)) && fregu(i-1) ~= 0
        rela_f(i-1) = abs(fregu(i)-fregu(i-1))/abs(fregu(i-1));
    end

    a1 = norm(U_newproj-U_before,'fro')/max(1,norm(U_newproj,'fro'));
    a2 = norm(V_newproj-V_before,'fro')/max(1,norm(V_newproj,'fro'));
    a3 = norm(W_newproj-W_before,'fro')/max(1,norm(W_newproj,'fro'));

    U_old_im = U_new_im;
    V_old_im = V_new_im;
    W_old_im = W_new_im;
    U_oldproj = U_newproj;
    V_oldproj = V_newproj;
    W_oldproj = W_newproj;
    last_completed = i;

    if isStore == 1
        Ustore(:,:,i) = U_oldproj;
        Vstore(:,:,i) = V_oldproj;
        Wstore(:,:,i) = W_oldproj;
    end

    if check == 0 && ~isfinite(current_F)
        warning('HalpernBCD:InvalidObjective', ...
            'Nonfinite unsafeguarded objective at iteration %d.', i);
        break;
    end

    % With the periodic safeguard enabled, only stop at checkpoints.
    if i > min_iter && i > 1 && (check == 0 || checkpoint_due)
        relchange = abs(fregu(i)-fregu(i-1))/max(1,abs(fregu(i-1)));
        if max([relchange,a1,a2,a3]) < epsilon
            break;
        end
    end
end

% A time cap can occur before the next check. Return an accepted checkpoint
% rather than an unchecked intermediate candidate in the safeguarded mode.
if check == 1 && last_completed > 0 && ...
        (isempty(checkpoint_iters) || checkpoint_iters(end) ~= last_completed)
    U_oldproj = Z_U;
    V_oldproj = Z_V;
    W_oldproj = Z_W;
    partial_interval_discarded = true;
    % Match the final reported objective and stored iterate to the output.
    fregu(last_completed) = F_checkpoint;
    f(last_completed) = F_checkpoint - 0.5*xi*( ...
        norm(Z_U,'fro')^2+norm(Z_V,'fro')^2+norm(Z_W,'fro')^2);
    if last_completed > 1
        rela_f(last_completed-1) = abs(fregu(last_completed)-fregu(last_completed-1)) / ...
            max(1,abs(fregu(last_completed-1)));
    end
    if isStore == 1
        Ustore(:,:,last_completed) = Z_U;
        Vstore(:,:,last_completed) = Z_V;
        Wstore(:,:,last_completed) = Z_W;
    end
end

out.f = f(1:last_completed);
out.fregu = fregu(1:last_completed);
out.t = t(1:last_completed);
out.f_hat = out.f;
out.f0 = f0;
out.t0 = t0;
out.rela_f = rela_f(1:max(0,last_completed-1));
out.check_interval = check_interval;
out.checkpoint_iters = checkpoint_iters;
out.checkpoint_f = checkpoint_obj;
out.reference_f = reference_obj;
out.check_record = check_record;
out.num_rollbacks = sum(check_record);
out.num_checks = numel(check_record);
out.reference_failures = reference_failures;
out.partial_interval_discarded = partial_interval_discarded;
out.total_runtime = toc(clock_start);
if isStore == 1
    out.Ustore = Ustore(:,:,1:last_completed);
    out.Vstore = Vstore(:,:,1:last_completed);
    out.Wstore = Wstore(:,:,1:last_completed);
end
fprintf('HalpernBCD periodic version finished.\n');
end
