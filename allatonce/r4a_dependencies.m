function report = r4a_dependencies(methods,strict)
%R4A_DEPENDENCIES Check the isolated native hooks and record their identities.
% Preparing GN creates a separate source copy from installed Tensorlab; no
% Tensorlab source is redistributed. L-BFGS-B needs its separate MEX build.
if nargin<1 || isempty(methods), methods={'AHALS','HER','GN','L-BFGS-B'}; end
if nargin<2, strict=true; end
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
bases=cell(size(methods));
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k}); bases{k}=spec.base_method;
end
bases=unique(bases,'stable');
report=struct('all_available',true,'missing',{{}}, ...
    'base_methods',{bases},'matlab_version',version,'platform',computer, ...
    'AHALS',struct,'HER',struct,'GN',struct,'LBFGSB',struct);
for k=1:numel(bases)
    try
        switch bases{k}
            case {'AHALS','HER'}
                report.(bases{k})=r4_dependencies(bases(k),true);
            case 'GN'
                r4_dependencies({'GN'},true);
                report.GN=r4a_build_gn();
                report.GN.kernel_files={'cpdgen.m','mtkrprod.m','mpcg.m'};
                report.GN.kernel_sha256=cell(size(report.GN.kernel_files));
                tensorlab_root=fileparts(report.GN.source);
                for j=1:numel(report.GN.kernel_files)
                    filename=fullfile(tensorlab_root,report.GN.kernel_files{j});
                    if ~isfile(filename)
                        error('R4A:GNKernelSource','Missing Tensorlab kernel source: %s',filename);
                    end
                    report.GN.kernel_sha256{j}=rr2_file_sha256(filename);
                end
            case 'L-BFGS-B'
                binary=which('r4a_lbfgsb_mex');
                if exist('r4a_lbfgsb_mex','file')~=3
                    error('R4A:MissingHook','Run r4a_build_lbfgsb(lbfgsb_root) once.');
                end
                metadata=fullfile(fileparts(binary),'r4a_lbfgsb_build.mat');
                if ~isfile(metadata)
                    error('R4A:MissingBuildRecord','Rebuild the hook with r4a_build_lbfgsb(lbfgsb_root).');
                end
                loaded=load(metadata,'build_info');
                info=loaded.build_info;
                gateway=fullfile(fileparts(mfilename('fullpath')),'r4a_lbfgsb_mex.c');
                if ~isfield(info,'gateway_sha256') || ...
                        ~strcmp(info.gateway_sha256,text_hash(fileread(gateway)))
                    error('R4A:StaleHook','The C gateway changed. Rebuild with r4a_build_lbfgsb(lbfgsb_root).');
                end
                source=fullfile(info.source_root,'src','lbfgsb.c');
                if ~isfile(source)
                    error('R4A:MissingHookSource','The recorded L-BFGS-B source moved. Rebuild using its current source root.');
                end
                source_text=fileread(source);
                source_text=strrep(source_text,sprintf('\r\n'),sprintf('\n'));
                source_text=strrep(source_text,sprintf('\r'),sprintf('\n'));
                source_text=[regexprep(source_text,'\s+$',''),sprintf('\n')];
                expected=r4a_patch_lbfgsb(source_text);
                if ~strcmp(info.patched_source_sha256,text_hash(expected))
                    error('R4A:StaleHook','The native kernel or accepted-step patch changed. Rebuild the hook.');
                end
                info.binary=binary; info.binary_sha256=rr2_file_sha256(binary);
                info.original_mex=which('lbfgsb_wrapper');
                report.LBFGSB=info;
            otherwise
                error('R4A:Base','Unsupported method family %s.',bases{k});
        end
    catch exception
        report.all_available=false;
        report.missing{end+1}=[bases{k},': ',exception.message]; %#ok<AGROW>
        if strict, rethrow(exception); end
    end
end
end

function value=text_hash(text)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(unicode2native(text,'UTF-8')),'int8'));
bytes=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(bytes,2).',1,[]));
end
