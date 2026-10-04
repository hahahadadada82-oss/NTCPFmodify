function [check_record,U_oldproj,V_oldproj,W_oldproj,out] = HalpernBCD(Y,r,check, opt)
% Computes order-3 NCPD via BCD with various halpern settings with AHALS
% === Inputs ==============================================================
% Y, r           : order-3 data tensor and factorization rank
%                  if Y has 1 cell, then Y{1} is the data tensor
%                  if Y has 4 cell, Y is stored in Tucker form
%                  Y{1,2,3} are mode-factors A,B,C, Y{4} is core tensor G
% opt (algorithm parameters)
%  .timemax      : max run time(sec), default 60
%  .itermax      : max num iterations of outer loop, default 100
%  .inneritermax : max num iteration of inner loop, default 50
%  .U .V .W      : initial mode-1,2,3 NN factors U,V,W <-- must present
%  .isStore      : =1 store intermediate U,V,W of iterations
%                  deafult =0 (off)
%  .stepmethod   : 'common','anchor','fromapp','fromBB'(default)
%  .modify       : 'y1','y2','n'(default)
%  .projchoose   : 'before','after'(default)
%  .epsilon      : precision for stopping criteria
% === Output ==============================================================
% U,V,W          : estimated mode-1,2,3 NN factors
%                  reconstruct data by tensorForm(dims,U,V,W)
% out (algorithm output)
%  .f            : cost in each iteration
%  .t            : timestamp of each iteration
%  .f0           : initial cost value
%  .t0           : time used for initialization
%  .Ustore       : intermediate U of all iteration (if isStore = 1)
%                  same for Vstore, Wstore
% Note. Computation of factor fitting error is done outside this function
%% Time
time_start = tic; % Mark the time flag of the start of the whole code
time_f     = 0;   % Hold the total amount of time on computing f (note the time on computing f_hat is included)
%% Input handling and initlaizations
if (nargin < 3) opt = []; end
% Input opt handling for function initlaizations
[U_old,V_old,W_old,timemax,itermax,inneritermax,stepmethod,modify,projchoose,epsilon,isStore,Ustore,Vstore,Wstore,xi]=ini(opt,r);
U0=max(U_old,0);
V0=max(V_old,0);
W0=max(W_old,0);
U_oldproj=U0;
V_oldproj=V0;
W_oldproj=W0;
U_old_im=U0;
V_old_im=V0;
W_old_im=W0;
check_record = [];
min_iter = 5;
%% Algorithm initialization
 % get norm_squared and mode-1,2,3 unfolding of Y, and Tucker info 
 [normY2,Y_mode,isTucker,G_mode,Gvec] = dim_norm_mode(Y);
 % Allocate space for cost value, compute initial cost
 f  = zeros(1,itermax); 
 fregu  = zeros(1,itermax);
 f_accregu  = zeros(1,itermax);
 rela_f = zeros(1,itermax-1);
 %compute initial f
 if isTucker == 0      f0 = objfun(1,normY2,W_oldproj,U_oldproj,V_oldproj,Y_mode{3}); fregu0=objfun_regu(xi,1,normY2,W_oldproj,U_oldproj,V_oldproj,Y_mode{3});
 end
 fregu_old=fregu0;
 f_hat = f; 
 fregu_hat = fregu;
  
t0 = toc(time_start) - time_f; % all the initialization time
if (t0>=timemax) error('Initialization run longer then max runtime, set opt.timemax bigger'); end
t_now = t0;

%% Main Loop
i = 1; % iteration counter for the main loop
while i <= itermax && t_now < timemax
    %{
    % Notations for understanding : -- Normal version --
    %    f = 0.5|| Y - U * V * W ||_F^2
    %      = 0.5||Y||_F^2 + 0.5|| U * V * W ||_F^2 - < Y, U * V * W>
    % Then according to subject of U,V,W, we have
    % f(U) = 0.5||Y||_F^2 + 0.5|| U * (V*W) ||_F^2 - < Y_1 kr(V,W), U>
    %      = 0.5||Y||_F^2 + 0.5<QuU, U> - <Pu,U>
    % f(V) = 0.5||Y||_F^2 + 0.5|| V * (U*W) ||_F^2 - < Y_2 kr(U,W), V>
    %      = 0.5||Y||_F^2 + 0.5<QvV, W> - <Pv,V>
    % f(W) = 0.5||Y||_F^2 + 0.5|| W * (U*V) ||_F^2 - < Y_3 kr(U,v), W>
    %      = 0.5||Y||_F^2 + 0.5<QwW, W> - <Pw,W>
    % -- Tucker version with Y = (A*B*C)G --
    %    f = 0.5|| (A*B*C)G - U * V * W ||_F^2;
    %      = 0.5||Y||_F^2 + 0.5|| U * V * W ||_F^2 - < G, A'U * B'V * C'W>
    % Then according to subject of U,V,W, we have
    % f(U) = 0.5||Y||_F^2 + 0.5|| U * (V*W) ||_F^2 - < AG_1 kr(B'V,C'W), U>
    %      = 0.5||Y||_F^2 + 0.5<QuU, U> - <Pu,A'U>
    % f(V) = 0.5||Y||_F^2 + 0.5|| V * (U*W) ||_F^2 - < BG_2 kr(A'U,C'W), V>
    %      = 0.5||Y||_F^2 + 0.5<QvV, W> - <Pv,B'V>
    % f(W) = 0.5||Y||_F^2 + 0.5|| W * (U*V) ||_F^2 - < CG_3 kr(A'U,B'V), W>
    %      = 0.5||Y||_F^2 + 0.5<QwW, W> - <Pw,C'W>
    %}
    flag = 0;
    %% *** On U ***
     % Compute parameters for update
     Qu = (V_oldproj'*V_oldproj).*(W_oldproj'*W_oldproj);
     if isTucker == 0
        Pu = Y_mode{1}*kr(V_oldproj,W_oldproj); % 1 full size MTTKRP, costly 
     end
     U_new_im = BCD_blkUpdt(xi, U_oldproj, Qu, Pu, inneritermax);
     % Calculate Halpern step
     [beta,U_newproj]=halpernstep(i,U0,U_old_im,U_oldproj,U_new_im,stepmethod,modify,projchoose);
     % Do modification
     U = (1-beta)*U_newproj + beta*U0; 
     U_newproj = max(0,U);  
     if check==1 && i>1&&mod(i,3)==1
         [fregu_check, t_fregu1] = objfun_regu(xi,1,normY2,W_oldproj,U_newproj,V_oldproj,Y_mode{3});
         %fprintf(['k=%d U: old=%.16e, acc=%.16e, ', '||Uim-Uold||=%.3e, ||Uacc-Uold||=%.3e\n'], i,fregu_old,fregu_check, norm(U_new_im-U_oldproj,'fro'),norm(U_newproj-U_oldproj,'fro'));
         if fregu_check>=max(fregu(i-3:i-1))
             U_newproj=U_new_im;
             [fregu_old, t_fregu2] = objfun_regu(xi,1,normY2,W_oldproj,U_new_im,V_oldproj,Y_mode{3});
             flag=1;
         else
             fregu_old = fregu_check;
         end
         check_record=[check_record,flag]; 
     end

     %% *** On V ***
     flag=0;
     % Compute parameters for update
     Qv = (U_newproj'*U_newproj).*(W_oldproj'*W_oldproj); 
     if isTucker == 0
        Pv = Y_mode{2}*kr(U_newproj,W_oldproj); % 1 full size MTTKRP, costly
     end
     % Perform the block update
     V_new_im = BCD_blkUpdt(xi, V_oldproj, Qv, Pv, inneritermax);
     [beta,V_newproj]=halpernstep(i,V0,V_old_im,V_oldproj,V_new_im,stepmethod,modify,projchoose);
     V = (1-beta)*V_newproj + beta*V0; 
     V_newproj = max(0,V); 

     if check==1 && i>1&&mod(i,3)==1
         [fregu_check, t_fregu1] = objfun_regu(xi,1,normY2,W_oldproj,U_newproj,V_newproj,Y_mode{3});
         %fprintf(['k=%d V: old=%.16e, acc=%.16e, ', '||Vim-Vold||=%.3e, ||Vacc-Vold||=%.3e\n'],i,fregu_old,fregu_check,norm(V_new_im-V_oldproj,'fro'),norm(V_newproj-V_oldproj,'fro'));
         if fregu_check>=max(fregu(i-3:i-1))
             V_newproj=V_new_im;
             [fregu_old, t_fregu2] = objfun_regu(xi,1,normY2,W_oldproj,U_newproj,V_new_im,Y_mode{3});
             flag=1;
         else
            fregu_old = fregu_check;
         end
         check_record=[check_record,flag]; 
     end
     
    %% *** On W ***
    flag=0;
     % Compute parameters for update
     Qw = (U_newproj'*U_newproj).*(V_newproj'*V_newproj); 
     if isTucker == 0
       Pw = Y_mode{3}*kr(U_newproj,V_newproj); % 1 full size MTTKRP, costly 
     end
     W_new_im = BCD_blkUpdt(xi, W_oldproj, Qw, Pw, inneritermax); 
     
     [beta,W_newproj]=halpernstep(i,W0,W_old_im,W_oldproj,W_new_im,stepmethod,modify,projchoose);
     W = (1-beta)*W_newproj + beta*W0; 
     W_newproj = max(0,W); 

     if check==1 && i>1&&mod(i,3)==1
         [fregu_check, t_fregu1] = objfun_regu(xi,1,normY2,W_newproj,U_newproj,V_newproj,Y_mode{3});
         %fprintf(['k=%d W: old=%.16e, acc=%.16e, ','||Wim-Wold||=%.3e, ||Wacc-Wold||=%.3e\n'], i,fregu_old,fregu_check, norm(W_new_im-W_oldproj,'fro'), norm(W_newproj-W_oldproj,'fro'));
         if fregu_check>=max(fregu(i-3:i-1))
             W_newproj=W_new_im;
             [fregu_old, t_fregu2] = objfun_regu(xi,1,normY2,W_new_im,U_newproj,V_newproj,Y_mode{3});
             flag=1;
         else
            fregu_old = fregu_check;
         end
         check_record=[check_record,flag]; 
     end
     
     f_acc = objfun(2, normY2, W_newproj,Pw,Qw);
     f_accregu(i)=f_acc+xi/2*(norm(U_newproj,'fro')^2+norm(V_newproj,'fro')^2+norm(W_newproj,'fro')^2);
     
    
    %% Error computations
    if isTucker == 0
        f_hat(i)    = f_acc; % f_hat, time included
        [f(i), t_f] = objfun(1,normY2,W_newproj,U_newproj,V_newproj,Y_mode{3}); % f, time to be reduced
        [fregu(i), t_fregu] = objfun_regu(xi,1,normY2,W_newproj,U_newproj,V_newproj,Y_mode{3});
    end
    time_f = time_f  + t_f+t_fregu;
    a1=norm(U_newproj-U_oldproj,'fro')/norm(U_newproj,'fro');
    a2=norm(V_newproj-V_oldproj,'fro')/norm(V_newproj,'fro');
    a3=norm(W_newproj-W_oldproj,'fro')/norm(W_newproj,'fro');
    %fprintf(['END k=%d: f=%.16e, fregu=%.16e, ','dU=%.3e, dV=%.3e, dW=%.3e\n'],i,f(i),fregu(i),a1,a2,a3);
    if i>1
        rela_f(i-1) = abs(fregu(i)-fregu(i-1))/fregu(i-1);
    end
    U_old_im = U_new_im;     V_old_im = V_new_im;    W_old_im = W_new_im;
    U_oldproj = U_newproj;     V_oldproj = V_newproj;    W_oldproj = W_newproj;
    
    t(i)  = toc(time_start) - time_f; % time, including time to compute err
    t_now = t(i); 
    %% stopping criteria
    if i > min_iter&&i>1&&max([abs(fregu(i)-fregu(i-1))/fregu(i-1),a1,a2,a3])<epsilon%&&t_now>0.2 %可以重新设定为一个参数
        break;
    end
    
    %% Store, break check and iteration ++
    if isStore == 1 Ustore(:,:,i)=U_oldproj; Vstore(:,:,i)=V_oldproj; Wstore(:,:,i)=W_oldproj;end %Store intermediate U V W
    if isnan(f(i)) 
        warning('f=NaN');
        break; 
    end %Break if hit NaN
    i = i+1; % Iteration ++
end%endWhile

%% output processing
% min length of f and t
l = min([numel(find(f)) numel(find(f_hat)) numel(t)]);
out.f = f(1:l);
out.t = t(1:l);
out.f_hat = f_hat(1:l);
out.f0 = f0;
out.t0 = t0;
out.rela_f = rela_f(1:l-1);
                                %if ~exist('rs') out.rs = rs;end %restart stamp
% Intermediate U,V,W
if isStore == 1
  Ustore(:,:,l+1:end) = []; Vstore(:,:,l+1:end) = []; Wstore(:,:,l+1:end) = []; 
  out.Ustore = Ustore;      out.Vstore = Vstore;      out.Wstore = Wstore;
end
fprintf('HalpernBCD done! \n'); 
end%EOF