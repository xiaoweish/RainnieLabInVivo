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

BDAfreq = cell(numel(intervals),1);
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
blkDfreq = cell(size(blktrlinfo,3),1);

for b = 1:size(blktrlinfo,3)
  cfg = [];
  cfg.trials = ismember(BDAfreq{2}.trialinfo(:,1:3),blktrlinfo(:,:,b),'rows');
  
  blkDfreq{b} = ft_selectdata(cfg,BDAfreq{2});
end

%% prepare_neighbours determines what sensors may form clusters

cfg = [];
cfg.method         = 'distance';
cfg.neighbourdist  = 0.5;  % mm
cfg.elec           = rmvlargefields_TEM([configfolder 'elec_' ...
  ratT.MWA{r} '_' ratT.side{r} '.mat']);
neighbours        = ft_prepare_neighbours(cfg);
if any(cellfun(@numel,{neighbours(:).neighblabel}) < 3) || ...
    any(cellfun(@numel,{neighbours(:).neighblabel}) > 5)
  warning('unexpected # of neighbors')
  cfg = [];
  cfg.neighbours = neighbours;
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  ft_neighbourplot(cfg)
  keyboard
end

%% run stat test

cfg = [];
cfg.method            = 'montecarlo';
cfg.statistic         = 'ft_statfun_indepsamplesF';
cfg.correctm          = 'cluster';
cfg.clusteralpha      = 0.05;
cfg.clusterstatistic  = 'maxsum';
cfg.minnbchan         = 2;
cfg.tail              = 0;
cfg.clustertail       = 0;
cfg.alpha             = 0.05;
cfg.numrandomization  = 500;
cfg.neighbours        = neighbours;

cfg.design  = [ones(1,5) 2*ones(1,5) 3*ones(1,5) 4*ones(1,5)];

cfg.ivar    = 1;  % uvar is trials, not matched across blocks (between-UO)

[stat] = ft_freqstatistics(cfg, blkDfreq{:});

%% plot significant differences in power spectra

cfg=[];
cfg.channel = {'A77'};
cfg.parameter = 'stat';
cfg.maskparameter = 'mask';
cfg.maskstyle     = 'outline';
cfg.zlim = [-5 5]
cfg.xlim    = [0 .7];
figure;
subplot(2,2,1);ft_singleplotTFR(cfg,stat);
cfg =[];
cfg.layout = '4D148.lay';
cfg.parameter = 'stat';
cfg.xlim = [0.06 0.3];
cfg.ylim = [5 8];
cfg.zlim = [-5 5]
subplot(2,2,2); ft_topoplotTFR(cfg,stat);
title('S1')
cfg.xlim = cfg.xlim+0.5;
subplot(2,2,4); ft_topoplotTFR(cfg,stat);
title('S2')

%% 
error('finish coding!')

