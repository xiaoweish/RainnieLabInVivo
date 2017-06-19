function do_ToneOnOffsetPower_OrigFear_TEM( r )
% DO_TONEONOFFSETPOWER_ORIGFEAR_TEM compares power changes at tone on/offset
% across blocks
%
%   This function is for within-subject visualization & stats on the output of
%   shortmtmfft.
%
%   Depends on global variables defined in info_origfear.
%
% written 6/19/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder ratT fsample stimuli phases intervals

%% create waitbar

wb = waitbar(0,['Preparing for tone on/offset power analysis on rat #' ...
  num2str(ratT.ratnums(r))]);

%% Load inputfile for each interval

freq = cell(2);
rownames = {'Before','After'};
colnames = {'Onset','Offset'};

for rn = 1:numel(rownames)
  for cn = 1:numel(colnames)
    %% load inputfile
    
    inputfile = [datafolder 'shortmtmfft' filesep num2str(ratT.ratnums(r)) ...
      filesep rownames{rn} 'Tone' colnames{cn} '_shockt_ICA_' ...
      num2str(ratT.ratnums(r)) 'shortmtmfft.mat'];
    
    freq{rn,cn} = rmvlargefields_TEM(inputfile);
  end
end

%% normalize after by before (dB transform of power ratio)

cfg = [];
cfg.parameter = 'powspctrm';
cfg.operation = '10*log10(x1./x2)';

freqchange = cell(1,2);

for cn = 1:numel(colnames)
  if ~isequal(freq{1,cn}.trialinfo(:,1:3),freq{2,cn}.trialinfo(:,1:3))
    [~,I12] = ismember(freq{1,cn}.trialinfo(:,1:3), ...
      freq{2,cn}.trialinfo(:,1:3),'rows');
    [~,I21] = ismember(freq{2,cn}.trialinfo(:,1:3), ...
      freq{1,cn}.trialinfo(:,1:3),'rows');
    if ~all(I21)
      error('after trials are expected to match before trials')
    end
    if ~all(I12)
      cfg_trl = []; cfg_trl.trials = I21;
      freq{1,cn} = ft_selectdata(cfg_trl,freq{1,cn});
    end
    if ~isequal(freq{1,cn}.trialinfo(:,1:3),freq{2,cn}.trialinfo(:,1:3))
      error('trial selection failed')
    end
  end
  
  freqchange{cn} = ft_math(cfg,freq{2,cn},freq{1,cn});
  freqchange{cn}.trialinfo = freq{1,cn}.trialinfo(:,1:3);
end

%% smooth & downsample the spectra

for cn = 1:numel(colnames)
  DSfreqchange{cn} = freqchange{cn};
  DSfreqchange{cn}.freq = unique(round(freqchange{cn}.freq));
  DSfreqchange{cn}.powspctrm = nan(size(freqchange{cn}.powspctrm,1), ...
    size(freqchange{cn}.powspctrm,2), numel(DSfreqchange{cn}.freq));
  for f = 1:numel(DSfreqchange{cn}.freq)
    fndx = abs(freqchange{cn}.freq-DSfreqchange{cn}.freq(f)) < 1;
    DSfreqchange{cn}.powspctrm(:,:,f) = mean(freqchange{cn}.powspctrm(:,:,fndx),3,'omitnan');
  end
end

%% run within-subject stats on power spectra
% start with simple ANOVA during 4 tones (norm by before) per each of 4 blocks

%% prepare_neighbours determines what sensors may form clusters

cfg = [];
cfg.method         = 'distance';
cfg.neighbourdist  = 1;  % mm
cfg.elec           = rmvlargefields_TEM([configfolder 'elec_' ...
  ratT.MWA{r} '_' ratT.side{r} '.mat']);
neighbours        = ft_prepare_neighbours(cfg);
if any(cellfun(@numel,{neighbours(:).neighblabel}) < 7)
  warning('unexpected # of neighbors')
  cfg = [];
  cfg.neighbours = neighbours;
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  ft_neighbourplot(cfg)
  keyboard
end

%% select data

blks = {'Hab','Acq','Rcl','Ext'};
blktrlinfo = cat(3, [(6:10)' ones(5,1) ones(5,1)], ...
  [(13:17)' ones(5,1) ones(5,1)], [(1:5)' ones(5,1) 2*ones(5,1)], ...
  [(11:15)' ones(5,1) 3*ones(5,1)]);
blkfreq = cell(size(blktrlinfo,3),1);

for cn = 1:numel(colnames)  % tone on/offset
  for b = 1:size(blktrlinfo,3)
    cfg = [];
    cfg.trials = ismember(DSfreqchange{cn}.trialinfo(:,1:3), blktrlinfo(:,:,b), ...
      'rows');
    
    blkfreq{b} = ft_selectdata(cfg,DSfreqchange{cn});
    
    cfg = [];
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    cfg.comment = [blks{b} ' tone ' colnames{cn}];
    figure;
    ft_multiplotER(cfg,blkfreq{b})
  end
  
  %% run stat test
  
  cfg = [];
  cfg.method            = 'montecarlo';
  cfg.statistic         = 'ft_statfun_indepsamplesF';
  cfg.correctm          = 'cluster';
  cfg.clusteralpha      = 0.1;
  cfg.clusterstatistic  = 'maxsum';
  cfg.minnbchan         = 2;
  cfg.tail              = 1;  % required for F-stats
  cfg.clustertail       = 1;  % required for F-stats
  cfg.alpha             = 0.1;
  cfg.numrandomization  = 500;
  cfg.neighbours        = neighbours;
  
  cfg.design  = [ones(1,5) 2*ones(1,5) 3*ones(1,5) 4*ones(1,5)];
  
  cfg.ivar    = 1;  % uvar is trials, not matched across blocks (between-UO)
  
  stat{cn} = ft_freqstatistics(cfg, blkfreq{:});
end

%% plot significant differences in power spectra

for cn = 1:numel(colnames)  % tone on/offset
  cfg=[];
  cfg.channel         = 'AD02'; % ratT.mPFC{r};
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'box';
  % cfg.zlim            = [-5 5];
  % cfg.xlim            = [0 .7];
  figure; subplot(2,2,1:2);
  ft_singleplotER(cfg,stat{cn}); title(['Tone ' colnames{cn}])
  cfg =[];
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.xlim = [2 2.5];
  % cfg.ylim = [5 8];
  % cfg.zlim = [-5 5];
  subplot(2,2,3); ft_topoplotER(cfg,stat{cn});
  title('Delta')
  cfg.xlim = [53.4 54.3];
  subplot(2,2,4); ft_topoplotTFR(cfg,stat{cn});
  title('Mid-Gamma')
end

%%
error('finish coding!')

