function out = demo_ntcpf(guarded)
%DEMO_NTCPF Run one small, reproducible HFB-E-BF solve in memory.
%   demo_ntcpf(false)  % unchecked (default)
%   demo_ntcpf(true)   % enable the paper's periodic safeguard
if nargin<1, guarded=false; end
validateattributes(guarded,{'logical','numeric'},{'scalar','binary'});
RunMeFirst;
saved=rng;
cleanup=onCleanup(@()rng(saved)); %#ok<NASGU>
rng(1,'twister');
dims=[18,20,22];
rank_value=3;
Y=tensorForm(dims,rand(dims(1),rank_value),rand(dims(2),rank_value),rand(dims(3),rank_value));
opt=struct('U',rand(dims(1),rank_value),'V',rand(dims(2),rank_value), ...
    'W',rand(dims(3),rank_value),'stepmethod','HFB','modify','E','projchoose','BF', ...
    'xi',1e-30,'inner_tolerance',0.1,'inneritermax',500,'epsilon',1e-6, ...
    'timemax',15,'itermax',30,'check_interval',5, ...
    'safeguard_decrease_fraction',0.1,'halpern_local_linesearch',false);
[~,~,~,~,out]=HalpernBCD(Y,rank_value,double(guarded),opt);
assert(isempty(out.failure_message),'Demo failed: %s',out.failure_message);
assert(isfinite(out.final_f) && isfinite(out.final_kkt),'Nonfinite demo result.');
assert(out.check_interval==5 && out.safeguard_decrease_fraction==0.1);
fprintf('HFB-E-BF | guard=%d | q=%d | theta=%.1f | %d checks | %d rollbacks\n', ...
    guarded,out.check_interval,out.safeguard_decrease_fraction,out.num_checks,out.num_rollbacks);
fprintf('Status %s | iterations %d | fit %.6g | KKT %.6g\n', ...
    out.status,out.iterations,out.final_f,out.final_kkt);
end
