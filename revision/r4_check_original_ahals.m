function report = r4_check_original_ahals()
%R4_CHECK_ORIGINAL_AHALS Preserve the author's original inner routine.
% The source fingerprint permits CRLF/LF conversion only. Behavioral checks
% protect the five-input interface, denominator-only xi, zero-row revival,
% and the original delta=0.1 SQUARED-change stopping rule.
% No positive-xi ridge minimizer or measured inner-sweep count is asserted.
root=r4_setup();
filename=fullfile(root,'ncpd_algos','BCD_blkUpdt.m');
resolved=which('BCD_blkUpdt');
assert(strcmpi(strrep(resolved,'\','/'),strrep(filename,'\','/')), ...
    'A different BCD_blkUpdt shadows the preserved original routine.');
expected_sha256='95d64ecfda1d12c2f87b64d20bc0e49c79dda1aab464bc1f9407bb41300dbb88';
actual_sha256=source_sha256_lf(filename);
assert(strcmp(actual_sha256,expected_sha256), ...
    'The original BCD_blkUpdt source changed (only CRLF/LF conversion is permitted).');
assert(nargin('BCD_blkUpdt')==5 && nargout('BCD_blkUpdt')==1, ...
    'The original AHALS interface is five inputs and one output.');

% One original damped scalar update is 10+(3-2*10)/(2+0.5)=3.2.
% The ridge coordinate minimizer 1.2 is deliberately NOT the expected value.
scalar_answer=BCD_blkUpdt(0.5,10,2,3,1);
assert(abs(scalar_answer-3.2)<1e-12, ...
    'The preserved denominator-only xi update no longer gives 3.2.');

% A vanished component is revived from the largest remaining entry. This
% tests the actual original safety rule rather than assuming zero locking.
revived=BCD_blkUpdt(0,[1,2],eye(2),[0,2],1);
assert(revived(1)>0 && abs(revived(1)-2e-16)<=8*eps(2e-16) && revived(2)==2, ...
    'The original zero-component revival rule changed.');

% This positive quadratic has minimizer [1,1]. Starting at [.8,1.1],
% Gauss-Seidel changes shrink in norm by 1/4 per sweep. The first two
% iterates are [.95,1.025] and [.9875,1.00625]. Thus the second squared
% change is 1/16 of the first, below .1, and the original rule stops there.
% A norm-ratio .1 rule would instead continue to a third sweep.
Q=[1,0.5;0.5,1]; P=[1.5,1.5];
threshold_answer=BCD_blkUpdt(0,[0.8,1.1],Q,P,20);
expected_two_sweeps=[0.9875,1.00625];
assert(norm(threshold_answer-expected_two_sweeps,Inf)<1e-12, ...
    'The original squared-change tolerance no longer stops at the second sweep.');

report=struct('passed',true,'source_sha256_lf',actual_sha256, ...
    'source_reference','original repository commit ed568f291596b0dc3e8f85c2cd19fa4bf3fb1a25: ncpd_algos/BCD_blkUpdt.m', ...
    'scalar_answer',scalar_answer,'zero_component_revived',true, ...
    'threshold_answer',threshold_answer,'squared_change_rule_preserved',true, ...
    'positive_ridge_minimizer_claim',false);
end

function fingerprint=source_sha256_lf(filename)
assert(usejava('jvm'),'Run MATLAB with its JVM to check the original source fingerprint.');
fid=fopen(filename,'rb');
assert(fid>=0,'Cannot read the original AHALS source.');
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8');
% char/uint8 roundtrip preserves bytes; only CRLF pairs are replaced.
normalized=uint8(strrep(char(bytes.'),sprintf('\r\n'),sprintf('\n')));
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(normalized(:),'int8'));
raw=typecast(digest.digest(),'uint8');
fingerprint=lower(reshape(dec2hex(raw,2).',1,[]));
end
