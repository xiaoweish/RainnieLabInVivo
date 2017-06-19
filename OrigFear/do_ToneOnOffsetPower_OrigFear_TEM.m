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

% %% smooth & downsample the spectra
%
% for cn = 1:numel(colnames)
%   DSfreqchange{cn} = freqchange{cn};
%   DSfreqchange{cn}.freq = unique(round(freqchange{cn}.freq));
%   DSfreqchange{cn}.powspctrm = nan(size(freqchange{cn}.powspctrm,1), ...
%     size(freqchange{cn}.powspctrm,2), numel(DSfreqchange{cn}.freq));
%   for f = 1:numel(DSfreqchange{cn}.freq)
%     fndx = abs(freqchange{cn}.freq-DSfreqchange{cn}.freq(f)) < 1;
%     DSfreqchange{cn}.powspctrm(:,:,f) = mean(freqchange{cn}.powspctrm(:,:,fndx),3,'omitnan');
%   end
% end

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
blktrlinfo = cat(3, [(4:10)' ones(7,1) ones(7,1)], ...
  [(11:17)' ones(7,1) ones(7,1)], [(1:7)' ones(7,1) 2*ones(7,1)], ...
  [(9:15)' ones(7,1) 3*ones(7,1)]);
blkfreq = cell(size(blktrlinfo,3),1);

for cn = 1:numel(colnames)  % tone on/offset
  for b = 1:size(blktrlinfo,3)
    cfg = [];
    cfg.trials = ismember(freqchange{cn}.trialinfo(:,1:3), blktrlinfo(:,:,b), ...
      'rows');
    
    blkfreq{b,cn} = ft_selectdata(cfg,freqchange{cn});
    
    cfg = [];
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    cfg.comment = [blks{b} ' tone ' colnames{cn}];
    figure;
    ft_multiplotER(cfg,blkfreq{b,cn})
    %     figure;
    %     errorbar(repmat(blkfreq{b,cn}.freq(:),1,16), ...
    %       squeeze(mean(blkfreq{b,cn}.powspctrm,1))', ...
    %       squeeze(std(blkfreq{b,cn}.powspctrm,0,1))')
  end
end

%% run within-subject stats on power spectra

stat = cell(numel(blks),numel(colnames));

for b = 1:size(blktrlinfo,3)
  for cn = 1:numel(colnames)  % tone on/offset
    cfg = [];
    cfg.method            = 'montecarlo';
    cfg.statistic         = 'ft_statfun_indepsamplesregrT';
    cfg.correctm          = 'cluster';
    cfg.clusteralpha      = 0.05;
    cfg.clusterstatistic  = 'maxsum';
    cfg.minnbchan         = 1;
    cfg.tail              = 0;
    cfg.clustertail       = 0;
    cfg.alpha             = 0.05;
    cfg.numrandomization  = 1000;
    cfg.neighbours        = neighbours;
    
    cfg.design  = 1:size(blkfreq{b,cn}.trialinfo,1);
    
    cfg.ivar    = 1;  % uvar = ivar (between-UO)
    
    stat{b,cn} = ft_freqstatistics(cfg, blkfreq{b,cn});
  end
end

%% plot significant differences in power spectra

for b = 1:size(blktrlinfo,3)
  for cn = 1:numel(colnames)  % tone on/offset
    cfg=[];
    cfg.channel         = 'AD02'; % ratT.mPFC{r};
    cfg.parameter       = 'stat';
    cfg.maskparameter   = 'mask';
    cfg.maskstyle       = 'box';
    % cfg.zlim            = [-5 5];
    % cfg.xlim            = [0 .7];
    figure; subplot(2,2,1:2);
    ft_singleplotER(cfg,stat{b,cn}); title(['Tone ' colnames{cn}])
    cfg =[];
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    cfg.parameter = 'stat';
    cfg.xlim = [2 2.5];
    % cfg.ylim = [5 8];
    % cfg.zlim = [-5 5];
    subplot(2,2,3); ft_topoplotER(cfg,stat{b,cn});
    title('Delta')
    cfg.xlim = [53.4 54.3];
    subplot(2,2,4); ft_topoplotTFR(cfg,stat{b,cn});
    title('Mid-Gamma')
  end
end

%%
error('finish coding!')

