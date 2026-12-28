function build = r4a_build_gn(tensorlab_root)
%R4A_BUILD_GN Add an accepted-step hook to a separate local Tensorlab copy.
% The installed nlsb_gndl.m is never edited. The generated copy preserves
% its native iteration loop and trust radius; only the commit of an already
% accepted whole-variable proposal is intercepted. With no dF.R4AcceptedStep
% callback the generated source differs solely in its top-level name.
% Unsupported source layouts fail explicitly instead of guessing a patch.
if nargin<1 || isempty(tensorlab_root)
    source=which('nlsb_gndl');
    assert(~isempty(source),'R4A:MissingGN','Add Tensorlab to the MATLAB path first.');
    tensorlab_root=fileparts(source);
end
source=fullfile(char(tensorlab_root),'nlsb_gndl.m');
assert(isfile(source),'R4A:MissingGNSource', ...
    'A readable Tensorlab nlsb_gndl.m is required: %s',source);
source_hash=rr2_file_sha256(source);
text=fileread(source);
text=strrep(text,sprintf('\r\n'),sprintf('\n'));
text=strrep(text,sprintf('\r'),sprintf('\n'));
signature='function\s*\[\s*z\s*,\s*output\s*\]\s*=\s*nlsb_gndl\s*\(\s*F\s*,\s*dF\s*,\s*lb\s*,\s*ub\s*,\s*z0\s*,\s*(options|varargin)\s*\)';
[first,last]=regexp(text,signature,'start','end');
assert(numel(first)==1,'R4A:GNSourceLayout', ...
    'Unsupported nlsb_gndl signature; no source was modified.');
entry=['r4a_gn_',source_hash(1:16),'_v1'];
header=strrep(text(first:last),'nlsb_gndl',entry);
text=[text(1:first-1),header,text(last+1:end)];
% Confirm both the accepted-state update and its enclosing marker. This
% patch is deliberately narrow: arbitrary newer releases are not rewritten.
marker='% Save current state.';
assert(numel(strfind(text,marker))==1,'R4A:GNSourceLayout', ...
    'Expected one native accepted-state marker; no source was modified.');
pattern='(?m)([ \t]*% Save current state\.\n[ \t]*if rho > 0\n)([ \t]*z = z1;\n[ \t]*z0 = serialize\(z\);)';
[first,last,tokens]=regexp(text,pattern,'start','end','tokens');
assert(numel(first)==1,'R4A:GNSourceLayout', ...
    'Unsupported native GN commit block; no source was modified.');
assert(contains(text,'output.delta(end+1)') && contains(text,'while ~output.info') && ...
    contains(text,'A = [real(z0)') && contains(text,'grad = serialize(dF.JHF(z))'), ...
    'R4A:GNSourceLayout','Required native GN state operations were not found.');
hook=sprintf([ ...
    '        %% R4A hook: native radius is retained from the base proposal.\n' ...
    '        if isfield(dF,''R4AcceptedStep'') && ~isempty(dF.R4AcceptedStep)\n' ...
    '            [z1,fval,r4a_changed] = dF.R4AcceptedStep( ...\n' ...
    '                z,z1,fval,output.iterations+1);\n' ...
    '            if r4a_changed\n' ...
    '                relstep = norm(serialize(z1)-z0)/norm(z0);\n' ...
    '                if isnan(relstep), relstep = 0; end\n' ...
    '            end\n' ...
    '        end\n']);
replacement=[tokens{1}{1},hook,tokens{1}{2}];
text=[text(1:first-1),replacement,text(last+1:end)];
cache_dir=fullfile(tempdir,'ntcpf_allatonce_gn',source_hash);
if ~isfolder(cache_dir), mkdir(cache_dir); end
generated=fullfile(cache_dir,[entry,'.m']);
created=~isfile(generated) || ~strcmp(fileread(generated),text);
if created
    temporary=[tempname(cache_dir),'.m'];
    file=fopen(temporary,'wb');
    assert(file>=0,'R4A:GNBuildWrite','Cannot write the generated GN hook.');
    cleaner=onCleanup(@()fclose(file));
    fwrite(file,unicode2native(text,'UTF-8'),'uint8');
    clear cleaner
    movefile(temporary,generated,'f');
    rehash;
end
addpath(cache_dir,'-begin');
build=struct('source',source,'source_sha256',source_hash, ...
    'generated_source',generated,'generated_sha256',rr2_file_sha256(generated), ...
    'entry_point',entry,'patch_version','native_accepted_step_v1', ...
    'state_policy','Retain the native base-proposal trust radius; rebuild the active set and next GN model at the actual accelerated iterate.');
if created
    fprintf('Ready: %s (native GN accepted-step hook; original source unchanged).\n',entry);
end
end
