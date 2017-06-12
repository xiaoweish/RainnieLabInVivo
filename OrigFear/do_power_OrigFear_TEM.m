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

freq = rmvlargefields_TEM(inputfile);

%% run within-subject stats on power spectra

cfg = [];
cfg.method           = 'montecarlo';
cfg.statistic        = 'ft_statfun_indepsamplesT';
cfg.correctm         = 'cluster';
cfg.clusteralpha     = 0.05;
cfg.clusterstatistic = 'maxsum';
cfg.minnbchan        = 2;
cfg.tail             = 0;
cfg.clustertail      = 0;
cfg.alpha            = 0.025;
cfg.numrandomization = 500;
% prepare_neighbours determines what sensors may form clusters
cfg_neighb.method    = 'distance';
cfg.neighbours       = ft_prepare_neighbours(cfg_neighb, dataFC);

design = zeros(1,size(freqFIC_planar_cmb.powspctrm,1) + size(freqFC_planar_cmb.powspctrm,1));
design(1,1:size(freqFIC_planar_cmb.powspctrm,1)) = 1;
design(1,(size(freqFIC_planar_cmb.powspctrm,1)+1):(size(freqFIC_planar_cmb.powspctrm,1)+...
  size(freqFC_planar_cmb.powspctrm,1))) = 2;

cfg.design           = design;
cfg.ivar             = 1;

[stat] = ft_freqstatistics(cfg, freqFIC_planar_cmb, freqFC_planar_cmb);

error('finish coding!')

%% plot significant differences in power spectra


