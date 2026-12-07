%% Parameters
clear; clc;
root=fileparts(mfilename('fullpath'));
addpath(root,'-begin');
assert(strcmpi(which('TSQAN'),fullfile(root,'TSQAN.m')),'Wrong TSQAN class path');
A=readmatrix(fullfile(root,'Measured95.csv'),'NumHeaderLines',1);
assert(isequal(size(A),[95 4]) && all(isfinite(A(:))));
p.FER=mean(A(:,4));
p.ETA=.56; p.VEL=.310010367623463; p.ALPHA=.17;
p.Rs=20e9; p.totalModes=64; p.keptModes=63;
p.NS=1e10; p.PE=.5; p.HEAD=.001; p.NET_EPS=1e-10; p.GROUP=8;
p.grid=3; p.trustedMethod='pairwise';
L_reconstruction=5; isolation=30;
out=fullfile(root,'Results'); if ~isfolder(out), mkdir(out); end

%% Network reconstruction and SKR
[q,users]=TSQAN.reconstruct(p,A);
writetable(users,fullfile(out,'Users304.csv'));
[rates,individual]=TSQAN.evaluateConditional(p,q,L_reconstruction,isolation);
writetable(rates,fullfile(out,'Reconstruction.csv'));
writetable(individual,fullfile(out,'UserRates.csv'));
