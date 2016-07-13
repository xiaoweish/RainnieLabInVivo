%% time-freq analysis of 200's 1st recall trial (raw) w/ topographic plot

close all; clearvars; clc;  % clean slate

info_fear               % load all background info (filenames, etc)

foi = 1.05.^(-6:103);   % freqs from 0.75-150 Hz progressing up by 5% each
tapsmofrq = foi/20;             % smooth each band by +/- 5%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
  tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = -30:min(t_ftimwin)/2:60;    % time windows overlap by at least 50%
errcnt = 0;                       % error count
errloc = [];                      % error location (r,p,t)

r = 1;  % Rat #200
p = 2;  % Recall
t = 1;  % Trial #1

%% calculate raw spectrograms & coherogram

% Raw LFP data divided into long, non-overlapping tone-triggered trials
inputfile = [datafolder 'RawLFPTrialData_' int2str(ratT.ratnums(r)) ...
  phases{p} '.mat'];

load(inputfile);

trials = find(data.trialinfo(:,1) == t);

cfg             = [];

cfg.method      = 'mtmconvol';
cfg.output      = 'powandcsd';
cfg.keeptrials  = 'no';
cfg.trials      = trials;

cfg.foi         = foi;
cfg.tapsmofrq   = tapsmofrq;
cfg.t_ftimwin   = t_ftimwin;
cfg.toi         = toi;
cfg.pad = 2^nextpow2(96000)/1000; % assumes longest trial is 96s

cfg.outputfile  = [datafolder 'SpecCoherograms_' ...
  int2str(ratT.ratnums(r)) phases{p} int2str(t) 'raw.mat'];

freq = ft_freqanalysis(cfg,data);

