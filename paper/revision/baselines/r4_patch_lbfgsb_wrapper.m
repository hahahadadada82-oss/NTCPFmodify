function patched = r4_patch_lbfgsb_wrapper(source)
%R4_PATCH_LBFGSB_WRAPPER Initialize the original wrapper's native workspace.
% The upstream numerical kernel is unchanged. Its triangular work arrays
% can contain locations read before being written, so malloc contents make
% otherwise identical runs depend on allocator history. The hook already
% zero-initializes wa; do the same in a temporary COPY of the official wrapper.
% Never overwrite the installed upstream lbfgsb_wrapper.c.
source=strrep(source,sprintf('\r\n'),sprintf('\n'));
source=strrep(source,sprintf('\r'),sprintf('\n'));
old='wa      = (double *)mxMalloc( (2*m*n + 5*n + 11*m*m + 8*m ) * sizeof(double) );';
new='wa      = (double *)mxCalloc( (2*m*n + 5*n + 11*m*m + 8*m ), sizeof(double) );';
positions=strfind(source,old);
if numel(positions)~=1
    error('R4:LBFGSBWrapperSourceVersion', ...
        'Expected one official wa allocation to initialize, found %d.',numel(positions));
end
patched=strrep(source,old,new);
end
