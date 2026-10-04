function [A_old, B_old, C_old, G_old, timemax, itermax, inneritermax, ...
          stepmethod, modify, projchoose, epsilon, isStore, ...
          Astore, Bstore, Cstore, Gstore] = ini_Tucker(opt, ranks)
% Initialize parameters for Tucker decomposition

r1 = ranks(1);
r2 = ranks(2);
r3 = ranks(3);

% Default values
if ~isfield(opt, 'timemax'), timemax = 60; else timemax = opt.timemax; end
if ~isfield(opt, 'itermax'), itermax = 100; else itermax = opt.itermax; end
if ~isfield(opt, 'inneritermax'), inneritermax = 50; else inneritermax = opt.inneritermax; end
if ~isfield(opt, 'stepmethod'), stepmethod = 'fromBB'; else stepmethod = opt.stepmethod; end
if ~isfield(opt, 'modify'), modify = 'n'; else modify = opt.modify; end
if ~isfield(opt, 'projchoose'), projchoose = 'after'; else projchoose = opt.projchoose; end
if ~isfield(opt, 'epsilon'), epsilon = 1e-6; else epsilon = opt.epsilon; end
if ~isfield(opt, 'isStore'), isStore = 0; else isStore = opt.isStore; end

% Check if initial values are provided
if ~isfield(opt, 'A') || ~isfield(opt, 'B') || ~isfield(opt, 'C') || ~isfield(opt, 'G')
    error('Initial values for A, B, C, G must be provided in opt');
end

A_old = opt.A;
B_old = opt.B;
C_old = opt.C;
G_old = opt.G;

% Preallocate storage if needed
Astore = []; Bstore = []; Cstore = []; Gstore = [];
if isStore == 1
    Astore = zeros(size(A_old, 1), r1, itermax);
    Bstore = zeros(size(B_old, 1), r2, itermax);
    Cstore = zeros(size(C_old, 1), r3, itermax);
    Gstore = zeros(r1, r2, r3, itermax);
end
end