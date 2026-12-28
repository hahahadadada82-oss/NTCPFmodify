function root = r4a_setup()
%R4A_SETUP Add the isolated whole-variable Halpern extension.
% This directory is deliberately outside the original experiment's hashed
% source directories. Installing it does not invalidate the 23-method runs.
here=fileparts(mfilename('fullpath'));
root=fileparts(here);
addpath(fullfile(root,'revision'));
r4_setup();
addpath(here,'-begin');
generated=fullfile(here,'generated');
if exist(generated,'dir'), addpath(generated,'-begin'); end
end
