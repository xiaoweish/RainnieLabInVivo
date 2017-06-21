function do_Spectrograms_OrigFear_TEM( r )
% DO_SPECTROGRAMS_ORIGFEAR_TEM quantifies spectrogram changes across t>0
% compared to t<0, one block of 3 trials at a time
%
%   This function is for within-subject visualization & stats using actvsbl
%   on the output of mtmconvol.
%
%   Depends on global variables defined in info_origfear.
%
% written 6/20/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder ratT fsample stimuli phases intervals ...
  blkedges blknames mainblocks

%% create waitbar

wb = waitbar(0,['Preparing for spectrogram analysis on rat #' ...
  num2str(ratT.ratnums(r))]);

%% prepare_neighbours determines what sensors may form clusters

neighbfile = [configfolder 'neighb_' ratT.MWA{r} '_' ratT.side{r} '.mat'];

if existfile_TEM(neighbfile)
  load(neighbfile)
else
  cfg = [];
  cfg.method          = 'distance';
  cfg.neighbourdist   = 1;  % mm
  cfg.elec            = [configfolder 'elec_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  neighbours          = ft_prepare_neighbours(cfg);
  if any(cellfun(@numel,{neighbours(:).neighblabel}) < 7)
    warning('unexpected # of neighbors')
    cfg = [];
    cfg.neighbours = neighbours;
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    ft_neighbourplot(cfg)
    keyboard
  end
end

%% loop through main blocks, splitting at t=0 & merging trials

freq = cell(numel(mainblocks),1);

for b = 1:numel(mainblocks)
  tones = ((blkedges(mainblocks(b))+1):blkedges(mainblocks(b)+1));  % overall trial #s
  
  if b < 3
    p = 1;  % no adjustment for tone #s in 1st recording
  else
    p = b - 1;
    tones = tones - sum(expected(p-1));   % adjust for previous recordings
  end
  
  trlfreq = cell(numel(tones),2);   % baseline (t<0) vs. activation (t>0)
  
  for tr = 1:numel(tones)
    %% define trial inputfile
    
    tn = tones(tr);   % trial number within phase
    
    inputfile = [datafolder 'mtmconvol' filesep num2str(ratT.ratnums(r)) ...
      filesep stimuli{1} num2str(tn) 'of' phases{p} '_shockt_ICA_' ...
      num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
    
    %% load inputfile, if it exists
    
    if ~existfile_TEM(inputfile)
      warning(['Skipping tone ' num2str(tn) ' of ' phases{p} ...
        ' because inputfile (' inputfile(numel(datafolder):end) ') was not found.'])
      continue  % to next tone
    end
    
    trlfreq{tr,1} = rmvlargefields_TEM(inputfile);
    
    %% split at t=0;
    
    cfg = [];
    cfg.toilim = [0 inf];
    trlfreq{tr,2} = ft_selectdata(cfg,trlfreq{tr,1});
    
    cfg.toilim = [-inf 0];
    trlfreq{tr,1} = ft_selectdata(cfg,trlfreq{tr,1});
    
  end
  
  %% merge freq data
  
  if any(isempty(trlfreq))
    warning(['Skipping ' blknames{mainblocks(b)} ' because not all inputfiles were found.'])
    continue  % to next blk
  end
  
  freq{b} = ft_appendfreq([],trlfreq{:});
  
  %% plot average spectrogram
  
  cfg = [];
  cfg.layout    = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.comment   = blknames{mainblocks(b)};
  cfg.feedback  = 'no';
  fig = figure(b); clf; fig.WindowStyle = 'docked';
  ft_multiplotER(cfg,freq{b})
  
end

%%
error('finish coding!')

%% run within-subject stats on power spectrograms

stat = cell(numel(mainblocks),1);

for b = 1:numel(mainblocks)
  cfg = [];
    cfg.method            = 'montecarlo';
    cfg.statistic         = 'ft_statfun_actvsblT';
    cfg.correctm          = 'cluster';
    cfg.clusteralpha      = 0.05;
    cfg.clusterstatistic  = 'maxsum';
    cfg.minnbchan         = 1;
    cfg.tail              = 0;
    cfg.clustertail       = 0;
    cfg.alpha             = 0.05;
    cfg.numrandomization  = 500;
    cfg.neighbours        = neighbours;
    
    cfg.design  = 1:size(blkfreq{b}.trialinfo,1);
    
    cfg.ivar    = 1;  % uvar = ivar (between-UO)
    
    stat{b} = ft_freqstatistics(cfg, blkfreq{b});
end

%% print & plot significant differences in power spectra

for b = 1:size(blktrlinfo,3)
  for cn = 1:numel(colnames)  % tone on/offset
    npos = sum([stat{b}.posclusters.prob] < 0.05);
    nneg = sum([stat{b}.negclusters.prob] < 0.05);
    bestch = zeros(npos+nneg+2,1);
    disp([newline 'Found clusters with significant positive (' ...
      num2str(npos) ') and negative (' num2str(nneg) ')' newline ...
      'correlations with trial #s within ' blks{b} ' Tone ' colnames{cn} ...
      ':' newline])
    cfg =[];
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    cfg.parameter = 'stat';
    cfg.feedback  = 'no';
    for n = 1:(npos + 1) % plot at least one that's not considered significant
      [ch,f] = find(stat{b}.posclusterslabelmat == n);
      bestch(n) = mode(ch);
      frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
      % plot mean +/- std across freqs for each chan w/in cluster
      figure; subplot(1,2,1); hold all
      for chI = unique(ch)'
        errorbar(blkfreq{b}.trialinfo(:,1), ...
          mean(blkfreq{b}.powspctrm(:,chI,f(ch == chI)),3), ...
          std(blkfreq{b}.powspctrm(:,chI,f(ch == chI)),0,3))
      end
      title([strjoin(stat{b}.label(unique(ch))) newline ...
        'have significant (p = ' num2str(stat{b}.posclusters(n).prob) ...
        ') positive correlations' newline ...
        'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz' newline ...
        'with trial #s within ' blks{b} ' Tone ' colnames{cn} ':'])
      % plot topographic extent of correlation
      cfg.xlim = frange; subplot(1,2,2); ft_topoplotER(cfg,stat{b});
    end
    for n = 1:(nneg + 1) % plot at least one that's not considered significant
      [ch,f] = find(stat{b}.negclusterslabelmat == n);
      bestch(npos + 1 + n) = mode(ch);
      frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
      % plot mean +/- std across freqs for each chan w/in cluster
      figure; subplot(1,2,1); hold all
      for chI = unique(ch)'
        errorbar(blkfreq{b}.trialinfo(:,1), ...
          mean(blkfreq{b}.powspctrm(:,chI,f(ch == chI)),3), ...
          std(blkfreq{b}.powspctrm(:,chI,f(ch == chI)),0,3))
      end
      title([strjoin(stat{b}.label(unique(ch))) newline ...
        'have significant (p = ' num2str(stat{b}.negclusters(n).prob) ...
        ') negative correlations' newline ...
        'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz' newline ...
        'with trial #s within ' blks{b} ' Tone ' colnames{cn} ':'])
      % plot topographic extent of correlation
      cfg.xlim = frange; subplot(1,2,2); ft_topoplotER(cfg,stat{b});
    end
    cfg=[];
    cfg.channel         = mode(bestch); % ratT.mPFC{r};
    cfg.parameter       = 'stat';
    cfg.maskparameter   = 'mask';
    cfg.maskstyle       = 'box';
    cfg.feedback        = 'no';
    figure; subplot(2,2,1:2)
    ft_singleplotER(cfg,stat{b});
    title([blks{b} ' Tone ' colnames{cn}])
    f = stat{b}.freq > 1.5 & stat{b}.freq < 4; subplot(2,2,3); hold all
    for ch = 1:numel(blkfreq{b}.label)
      errorbar(blkfreq{b}.trialinfo(:,1), ...
        mean(blkfreq{b}.powspctrm(:,ch,f),3), ...
        std(blkfreq{b}.powspctrm(:,ch,f),0,3))
    end
    title('Delta')
    f = stat{b}.freq > 45 & stat{b}.freq < 60; subplot(2,2,4); hold all
    for ch = 1:numel(blkfreq{b}.label)
      errorbar(blkfreq{b}.trialinfo(:,1), ...
        mean(blkfreq{b}.powspctrm(:,ch,f),3), ...
        std(blkfreq{b}.powspctrm(:,ch,f),0,3))
    end
    title('Mid-Gamma')
  end
end
