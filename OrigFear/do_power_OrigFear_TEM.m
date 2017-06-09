function do_power_OrigFear_TEM( r )
% DO_POWER_ORIGFEAR_TEM analyzes spectral power changes within & across trials
%
%   Currently skipping everything done by NormPlotTFA, since it's not able to be
%   done within FieldTrip.  Instead, this function is for within-subject stats
%   on the output of mtmfft.
%
%   Depends on global variables defined in info_origfear.
%
% written 6/9/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder ratT fsample stimuli phases 

%% create waitbar

wb = waitbar(0,['Preparing for power analysis on rat #' num2str(ratT.ratnums(r))]);

%% Load inputfile

inputfile = [datafolder 'mtmfft' filesep num2str(ratT.ratnums(r)) ...
  filesep 'BDATones_shockt_ICA_' num2str(ratT.ratnums(r)) 'mtmfft.mat'];

%% run within-subject stats on power spectra

error('finish coding!')

%% plot significant differences in power spectra


