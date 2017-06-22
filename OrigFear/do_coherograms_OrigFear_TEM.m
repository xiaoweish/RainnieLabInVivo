function do_coherograms_OrigFear_TEM( r )
% DO_COHEROGRAMS_ORIGFEAR_TEM quantifies coherogram differences across blocks
%
%   This function is for within-subject visualization & stats using
%   ft_statfun_indepsamplesZcoh on the output of mtmconvol.
%
%   Depends on global variables defined in info_origfear.
%
% written 6/22/17 by Teresa E. Madsen, Ph.D.

%% check for input

if nargin < 1
  info_origfear;  % metadata may not have been already loaded by master script
  r = 1;          % poster rat
end

%% declare global variables

global datafolder configfolder ratT fsample stimuli phases intervals ...
  blkedges blknames mainblocks expected

%% create waitbar

wb = waitbar(0,['Preparing for coherogram analysis on rat #' ...
  num2str(ratT.ratnums(r))]);

%% loop through main blocks, converting crsspctrm to cohspctrm

freq = cell(numel(mainblocks),4);   % trials will stay in separate blocks

for b = 1:numel(mainblocks)
  tones = ((blkedges(mainblocks(b))):blkedges(mainblocks(b)+1));  % overall trial #s
  % including one trial earlier than original definition of these blocks
  
  if b < 3
    p = 1;  % no adjustment for tone #s in 1st recording
  else
    p = b - 1;
    tones = tones - sum(expected(1:(p-1)));   % adjust for previous recordings
    if b == 3
      tones = tones + 1;  % want original block & one AFTER rather than before
    end
  end
  
  for tr = 1:numel(tones)
    %% define trial inputfile
    
    tn = tones(tr);   % trial number within phase
    
    % first, check whether it has already been converted to coherence
    outputfile1 = [datafolder 'coherograms' filesep num2str(ratT.ratnums(r)) ...
      filesep stimuli{1} num2str(tn) 'of' phases{p} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'mtmconvolTFAcoh.mat'];
    
    if existfile_TEM(outputfile1)
      %% load coherence
      
      freq{b,tr} = rmvlargefields_TEM(outputfile1);
      
    else
      %% load raw mtmconvol output
      
      inputfile = [datafolder 'mtmconvol' filesep num2str(ratT.ratnums(r)) ...
        filesep stimuli{1} num2str(tn) 'of' phases{p} '_ICA_' ...
        num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
      
      freq{b,tr} = rmvlargefields_TEM(inputfile);
      
      %% convert crsspctrm to cohspctrm & save
      
      cfg = [];
      cfg.method  = 'coh';
      cfg.complex = 'complex';
      cfg.outputfile = outputfile1;
      
      freq{b,tr} = ft_connectivityanalysis(cfg,freq{b,tr});
      
    end
    
    %% plot coherogram
    
    cfg = [];
    cfg.parameter     = 'cohspctrm';
    cfg.chancmb       = [ratT.mPFC(r) ratT.BLA(r)];
    cfg.comment       = [stimuli{1} num2str(tn) 'of' phases{p}];
    cfg.showscale     = 'no';
    cfg.feedback      = 'no';
    cfg.baseline      = [-inf -freq{b,tr}.cfg.t_ftimwin(1)];
    cfg.baselinetype  = 'absolute';
    
    fig = figure(sum(expected(1:(p-1)))+tn); clf; fig.WindowStyle = 'docked';
    ft_singleplotTFR(cfg,freq{b,tr})
    
      %%% try smoothing trial data??

  end
end

%% run within-subject stats on coherograms

cfg = [];
  cfg.method            = 'montecarlo';
  cfg.statistic         = 'ft_statfun_indepsamplesZcoh';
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
  
  ntrls = size(freq{b}.trialinfo,1);
  design  = [ones(ntrls,1), 2*ones(ntrls,1), 3*ones(ntrls,1), 4*ones(ntrls,1)];   % block #s
  cfg.design = design(:);
  cfg.ivar    = 1;  % UO is trials, not matched across blocks (i.e., no uvar)
  
  cfg.outputfile  = [datafolder 'coherograms' filesep num2str(ratT.ratnums(r)) ...
    filesep 'Compare' num2str(ntrls) 'perBlock_ICA_' ...
    num2str(ratT.ratnums(r)) 'stat_indepsZcoh.mat'];
  
  stat = ft_freqstatistics(cfg, freq{:});

%% print & plot (nearly) significant differences in coherograms

for b = 1:numel(stat)
  npos = sum([stat{b}.posclusters.prob] < 0.05);
  nneg = sum([stat{b}.negclusters.prob] < 0.05);
  bestch = zeros(npos+nneg+2,1);
  disp([newline 'Found clusters with significant positive (' ...
    num2str(npos) ') and negative (' num2str(nneg) ')' newline ...
    'changes from baseline during ' blknames{mainblocks(b)} ' Tones:' newline])
  cfg =[];
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.feedback  = 'no';
  timeavgBLfreq = nanmean(freq{b}.cohspctrm,4);   % individual timebins take too much memory to use in histograms below
  for n = 1:(npos + 1) % plot at least one that's not considered significant
    I = find(stat{b}.posclusterslabelmat == n);
    [ch,f,t] = ind2sub(size(stat{b}.posclusterslabelmat),I);
    bestch(n) = mode(ch);
    frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
    trange = [stat{b}.time(min(t)) stat{b}.time(max(t))];
    
    fig = figure(b*100+n); clf; fig.WindowStyle = 'docked';
    % plot value distributions within the cluster
    subplot(1,2,1); hold all;
    histogram(timeavgBLfreq(:,ch,f), 100, 'Normalization','probability');
    histogram(freq{b}.cohspctrm(:,I), 100, 'Normalization','probability');
    legend('Baseline','Activation')
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange; subplot(1,2,2);
    ft_topoplotTFR(cfg,stat{b});
    title(['Significant increase (p = ' num2str(stat{b}.posclusters(n).prob) ...
      ')' newline ...
      'in ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz Power ' ...
      'from ' num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'for ' strjoin(stat{b}.label(unique(ch)))])
  end
  for n = 1:(nneg + 1) % plot at least one that's not considered significant
    I = find(stat{b}.negclusterslabelmat == n);
    [ch,f,t] = ind2sub(size(stat{b}.negclusterslabelmat),I);
    bestch(npos+1+n) = mode(ch);
    frange = [stat{b}.freq(min(f)) stat{b}.freq(max(f))];
    trange = [stat{b}.time(min(t)) stat{b}.time(max(t))];
    
    fig = figure(b*100+1+npos+n); clf; fig.WindowStyle = 'docked';
    % plot value distributions within the cluster
    subplot(1,2,1); hold all;
    histogram(timeavgBLfreq(:,ch,f), 100, 'Normalization','probability');
    histogram(freq{b}.cohspctrm(:,I), 100, 'Normalization','probability');
    legend('Baseline','Activation')
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange; subplot(1,2,2);
    ft_topoplotTFR(cfg,stat{b});
    title(['Significant decrease (p = ' num2str(stat{b}.negclusters(n).prob) ...
      ')' newline ...
      'in ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz Power ' ...
      'from ' num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'for ' strjoin(stat{b}.label(unique(ch)))])
  end
  % plot stat
  fig = figure(b*100); clf; fig.WindowStyle = 'docked';
  cfg=[];
  cfg.channel         = mode(bestch); % ratT.mPFC{r};
  cfg.zlim            = stat{b}.cfg.clustercritval;
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'outline';
  cfg.feedback        = 'no';
  plotFTmatrix_TEM(cfg,stat{b});
  title([blknames{mainblocks(b)} ' During Tone vs. Before'])
end
end
