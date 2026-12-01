function report = r4_check_original_ahals()
%R4_CHECK_ORIGINAL_AHALS Compatibility alias for the regularized-kernel check.
% The author clarified that the optimized objective includes xi/2*||A||_F^2.
% This entry point now calls r4_check_regularized_ahals. It does NOT verify
% the original source bytes, denominator-only update, or zero-row revival.
% The original squared-change stopping rule and five-input interface are
% still checked by the new test, together with the ridge coordinate update.
report=r4_check_regularized_ahals();
report.compatibility_entrypoint='r4_check_original_ahals';
report.original_source_fingerprint_checked=false;
report.compatibility_note=[ ...
    'This is a compatibility alias for r4_check_regularized_ahals. ', ...
    'No original-source-byte or original-update equivalence is asserted.'];
end
