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

global datafolder configfolder ratT fsample stimuli phases intervals

%% create waitbar

wb = waitbar(0,['Preparing for power analysis on rat #' num2str(ratT.ratnums(r))]);

%% Load inputfile for each interval

% trlinfo = unique(tmpdat.trialinfo,'rows','stable');
% for tr = 1:size(trlinfo,1)  % trial # across all phases
for ti = 1:numel(intervals)   % B/D/A
  %% define outputfile
  
  inputfile = [datafolder 'mtmfft' filesep num2str(ratT.ratnums(r)) filesep ...
    intervals{ti} 'Tones_shockt_ICA_' num2str(ratT.ratnums(r)) 'mtmfft.mat'];
  
  BDAfreq{ti} = rmvlargefields_TEM(inputfile);
end

%% run within-subject stats on power spectra

%% start with simple ANOVA during 5 tones per each of 4 blocks

%% select data

blktrlinfo = cat(3, [(6:10)' ones(5,1) ones(5,1)], ...
  [(13:17)' ones(5,1) ones(5,1)], [(1:5)' ones(5,1) 2*ones(5,1)], ...
  [(11:15)' ones(5,1) 3*ones(5,1)]);
for b = 1:size(blktrlinfo,3)
  cfg = [];
  cfg.trials = ismember(BDAfreq{2}.trialinfo(:,1:3),blktrlinfo(:,:,b),'rows');
  
  blkDfreq{b} = ft_selectdata(cfg,BDAfreq{2});

%% run stat test

cfg = [];
cfg.method            = 'montecarlo';
cfg.statistic         = 'ft_statfun_indepsamplesT';
cfg.correctm          = 'cluster';
cfg.clusteralpha      = 0.05;
cfg.clusterstatistic  = 'maxsum';
cfg.minnbchan         = 2;
cfg.tail              = 0;
cfg.clustertail       = 0;
cfg.alpha             = 0.025;
cfg.numrandomization  = 500;
% prepare_neighbours determines what sensors may form clusters
cfg_neighb.method         = 'distance';
cfg_neighb.neighbourdist  = 0.5;  % mm
cfg_neighb.elec           = rmvlargefields_TEM([configfolder 'elec_' ...
  ratT.MWA{r} '_' ratT.side{r} '.mat']);
cfg.neighbours        = ft_prepare_neighbours(cfg_neighb);
if any(cellfun(@numel,{cfg.neighbours(:).neighblabel}) < 3) || ...
    any(cellfun(@numel,{cfg.neighbours(:).neighblabel}) > 5)
  warning('unexpected # of neighbors')
  disp([vertcat(cfg.neighbours(:).label) repmat(' has ',size(cfg.neighbours')) ...
    num2str(cellfun(@numel,{cfg.neighbours(:).neighblabel}')) ...
    repmat(' neighbors.',size(cfg.neighbours'))])
  keyboard
end

cfg.design = [ones(1,size(BDAfreq{1}.powspctrm,1)) ...
  2*ones(1,size(BDAfreq{2}.powspctrm,1)) ...
  3*ones(1,size(BDAfreq{3}.powspctrm,1)); BDAfreq{1}.trialinfo(:,1)' ...
  BDAfreq{2}.trialinfo(:,1)' BDAfreq{3}.trialinfo(:,1)'; ...
  BDAfreq{1}.trialinfo(:,3)' BDAfreq{2}.trialinfo(:,3)' ...
  BDAfreq{3}.trialinfo(:,3)'];

cfg.ivar             = 1:3;

[stat] = ft_freqstatistics(cfg, BDAfreq{:});

error('finish coding!')

%% plot significant differences in power spectra


