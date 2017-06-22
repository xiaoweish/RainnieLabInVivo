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

%% check for input

if nargin < 1
  info_origfear;  % metadata may not have been already loaded by master script
  r = 1;          % poster rat
end

%% declare global variables

global datafolder configfolder ratT fsample stimuli phases intervals ...
  blkedges blknames mainblocks expected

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

freq = cell(numel(mainblocks),2);   % baseline (t<0) vs. activation (t>0)

for b = 1:numel(mainblocks)
  tones = ((blkedges(mainblocks(b))+1):blkedges(mainblocks(b)+1));  % overall trial #s
  
  if b < 3
    p = 1;  % no adjustment for tone #s in 1st recording
  else
    p = b - 1;
    tones = tones - sum(expected(1:(p-1)));   % adjust for previous recordings
  end
  
  trlfreq = cell(numel(tones),2);   % baseline (t<0) vs. activation (t>0)
  
  for tr = 1:numel(tones)
    %% define trial inputfile
    
    tn = tones(tr);   % trial number within phase
    
    inputfile = [datafolder 'mtmconvol' filesep num2str(ratT.ratnums(r)) ...
      filesep stimuli{1} num2str(tn) 'of' phases{p} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
    
    %% load inputfile, if it exists
    
    if ~existfile_TEM(inputfile)
      warning(['Skipping tone ' num2str(tn) ' of ' phases{p} ...
        ' because inputfile (' inputfile(numel(datafolder):end) ') was not found.'])
      continue  % to next tone
    end
    
    trlfreq{tr,1} = rmvlargefields_TEM(inputfile);
    
    %% plot average spectrograms
  
    cfg = [];
    cfg.layout    = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    cfg.comment   = [stimuli{1} num2str(tn) 'of' phases{p}];
    cfg.showscale = 'no';
    cfg.feedback  = 'no';
    cfg.baseline         = [-inf -trlfreq{tr,1}.cfg.t_ftimwin(1)];
    cfg.baselinetype     = 'db';
    fig = figure(sum(expected(1:(p-1)))+tn); clf; fig.WindowStyle = 'docked';
    ft_multiplotTFR(cfg,trlfreq{tr,1})

%% split at t=0
    
    cfg = [];
    cfg.latency   = [0 inf];
    trlfreq{tr,2} = ft_selectdata(cfg,trlfreq{tr,1});
    trlfreq{tr,2}.trialinfo = [tn 1 p 2];
    
    cfg.latency   = [-inf 0];
    trlfreq{tr,1} = ft_selectdata(cfg,trlfreq{tr,1});
    trlfreq{tr,1}.trialinfo = [tn 1 p 1];
    
  end
  
  %% merge freq data & transform to dB
  
  if any(cellfun(@isempty,trlfreq(:)))
    warning(['Skipping ' blknames{mainblocks(b)} ' because not all inputfiles were found.'])
    continue  % to next blk
  end
  
  cfg = [];
  cfg.parameter = 'powspctrm';
  cfg.operation = '10*log10(x1)';
  
  freq{b,1} = ft_math(cfg,ft_appendfreq([],trlfreq{:,1}));
  freq{b,2} = ft_math(cfg,ft_appendfreq([],trlfreq{:,2}));
  
  assert(isequal(freq{b,1}.dimord,freq{b,2}.dimord,'rpt_chan_freq_time'))
  
  %% mark baseline powspctrm time/freq bins including data after t=0 as NaNs
    
  t_ftimwin = freq{b,1}.cfg.previous.previous{1}.previous.t_ftimwin;
    for f = 1:numel(freq{b,1}.freq)
      badt = freq{b,1}.time > -t_ftimwin(f);
      freq{b,1}.powspctrm(:,:,f,badt) = NaN;
    end
    
    badt = squeeze(all(all(all(isnan(freq{b,1}.powspctrm),1),2),3));
    freq{b,1}.time = freq{b,1}.time(~badt);
    freq{b,1}.powspctrm = freq{b,1}.powspctrm(:,:,:,~badt);
    
    %%% try smoothing trial data??
    
  %% adjust to same time windows (need to match for stat test)
  
  assert(isequal(freq{b,1}.trialinfo(:,1:3),freq{b,2}.trialinfo(:,1:3)))
  if ~isequal(numel(freq{b,1}.time),numel(freq{b,2}.time))
    [ntime,shorter] = min([numel(freq{b,1}.time),numel(freq{b,2}.time)]);
    assert(shorter == 1);
    freq{b,2}.time = freq{b,2}.time(1:ntime);
    freq{b,2}.powspctrm = freq{b,2}.powspctrm(:,:,:,1:ntime);
    freq{b,1}.time = freq{b,2}.time;
  end
  
%     %% plot average spectrograms
%   
%     cfg = [];
%     cfg.layout    = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
%     cfg.comment   = blknames{mainblocks(b)};
%     cfg.feedback  = 'no';
%     fig = figure(b); clf; fig.WindowStyle = 'docked';
%     ft_multiplotTFR(cfg,freq{b,2})
  
end

%% run within-subject stats on power spectrograms
% compares each time bin of active period to MEAN of all baseline time bins; so
% nonparametric stats won't help with the invalid measure of central tendency
% for the skewed baseline power data

stat = cell(numel(mainblocks),1);

for b = 1:numel(mainblocks)
  cfg = [];
  cfg.method            = 'montecarlo';
  cfg.statistic         = 'ft_statfun_actvsblT';  
  cfg.correctm          = 'cluster';
  cfg.clusteralpha      = 0.05;
  cfg.clusterstatistic  = 'maxsum';
  cfg.clusterthreshold  = 'nonparametric_individual';   
  cfg.minnbchan         = 1;
  cfg.tail              = 0;
  cfg.clustertail       = 0;
  cfg.alpha             = 0.05;
  cfg.numrandomization  = 200;
  cfg.orderedstats      = 'yes';  % saves more than just most intense random cluster?
  cfg.neighbours        = neighbours;
  
  ntrls = size(freq{b,1}.trialinfo,1);
  cfg.design  = [2*ones(1,ntrls), ones(1,ntrls); ... % 1 = active, 2 = baseline
    1:ntrls, 1:ntrls];
  
  cfg.ivar    = 1;
  cfg.uvar    = 2;
  
  cfg.outputfile  = [datafolder 'Spectrograms' filesep num2str(ratT.ratnums(r)) ...
      filesep blknames{mainblocks(b)} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'stat_actvsblT.mat'];
  
  stat = ft_freqstatistics(cfg, freq{b,:});
end

%% print & plot (nearly) significant differences in power spectrograms

for b = 1:numel(stat)
  pos = [];
  [pos.p,pos.I] = sort([stat{b}.posclusters.prob]);
  pos.n = find(pos.p < 0.05,1,'last');
  neg = [];
  [neg.p,neg.I] = sort([stat{b}.negclusters.prob]);
  neg.n = find(neg.p < 0.05,1,'last');
  bestch = zeros(pos.n+neg.n+2,1);
  disp([newline 'Found clusters with significant positive (' ...
    num2str(pos.n) ') and negative (' num2str(neg.n) ')' newline ...
    'changes from baseline during ' blknames{mainblocks(b)} ' Tones' newline])
  cfg =[];
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.feedback  = 'no';
  timeavgBLfreq = nanmean(freq{b,1}.powspctrm,4);   % individual timebins take too much memory to use in histograms below
  for n = 1:(pos.n + 1) % plot at least one that's not considered significant
    cI = pos.I(n);  % cluster index
    I = find(stat{b}.posclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{b}.posclusterslabelmat),I);
    bestch(n) = mode(ch);
    frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
    trange = [stat{b}.time(min(t)) stat{b}.time(max(t))];
    
    fig = figure(b*100+n); clf; fig.WindowStyle = 'docked';
    % plot power value distributions within the cluster
    subplot(1,2,1); hold all;
    histogram(timeavgBLfreq(:,ch,f), 100, 'Normalization','probability');
    histogram(freq{b,2}.powspctrm(:,I), 100, 'Normalization','probability');
    legend('Baseline','Activation')
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange; subplot(1,2,2);
    ft_topoplotTFR(cfg,stat{b});
    title(['Increase (p = ' num2str(stat{b}.posclusters(cI).prob) ...
      ')' newline ...
      'in ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz Power ' ...
      'from ' num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'for ' strjoin(stat{b}.label(unique(ch)))])
  end
  for n = 1:(neg.n + 1) % plot at least one that's not considered significant
    cI = neg.I(n);  % cluster index
    I = find(stat{b}.negclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{b}.negclusterslabelmat),I);
    bestch(pos.n+1+n) = mode(ch);
    frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
    trange = [stat{b}.time(min(t)) stat{b}.time(max(t))];
    
    fig = figure(b*100+1+pos.n+n); clf; fig.WindowStyle = 'docked';
    % plot power value distributions within the cluster
    subplot(1,2,1); hold all;
    histogram(timeavgBLfreq(:,ch,f), 100, 'Normalization','probability');
    histogram(freq{b,2}.powspctrm(:,I), 100, 'Normalization','probability');
    legend('Baseline','Activation')
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange; subplot(1,2,2);
    ft_topoplotTFR(cfg,stat{b});
    title(['Decrease (p = ' num2str(stat{b}.negclusters(cI).prob) ...
      ')' newline ...
      'in ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz Power ' ...
      'from ' num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'for ' strjoin(stat{b}.label(unique(ch)))])
  end
  % plot stat
  fig = figure(b*100); clf; fig.WindowStyle = 'docked';
  cfg=[];
  cfg.channel         = mode(bestch); % ratT.mPFC{r};
  cfg.zlim            = quantile(stat{b}.stat(stat{b}.mask),[0.05 0.95]);
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'outline';
  cfg.feedback        = 'no';
  plotFTmatrix_TEM(cfg,stat{b});
  title([blknames{mainblocks(b)} ' During Tone vs. Before'])
end
end
