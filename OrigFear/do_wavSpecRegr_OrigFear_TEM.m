function [output] = do_wavSpecRegr_OrigFear_TEM( r )
% DO_WAVSPECREGR_ORIGFEAR_TEM tests for wavelet powspctrm correlation with trl#,
% one block of 3 trials at a time
%
%   This function is for within-subject visualization & stats using
%   ft_statfun_indepsamplesregrT on the output of wavelet.
%
%   Depends on global variables defined in info_origfear.
%
% written 6/26/17 by Teresa E. Madsen, Ph.D.

%% check for input

if nargin < 1
  info_origfear;  % metadata may not have been already loaded by master script
  r = 1;          % poster rat
end

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases  ...
  intervals blkedges blknames mainblocks expected

%% create waitbar

wb = waitbar(0, ['Preparing for wavelet spectrogram analysis on rat #' ...
  num2str(ratT.ratnums(r))]);

%% prepare_neighbours determines what sensors may form clusters

neighbfile = [configfolder 'neighb_' ratT.MWA{r} '_' ratT.side{r} '.mat'];

if existfile_TEM(neighbfile)
  load(neighbfile)
else
  cfg = [];
  cfg.method        = 'distance';
  cfg.neighbourdist = 1;  % mm
  cfg.elec          = [configfolder 'elec_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  neighbours        = ft_prepare_neighbours(cfg);
  if any(cellfun(@numel,{neighbours(:).neighblabel}) < 7)
    warning('unexpected # of neighbors')
    cfg = [];
    cfg.neighbours = neighbours;
    cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
    ft_neighbourplot(cfg)
    keyboard
  end
end

%% loop through main blocks, loading data

freq      = cell(3,15);           % 15 tones per recording (start on Habit #3)
smtfreq   = cell(size(freq));     % smoothed and downsampled time axis
comptime  = nan(size(freq,1),3);  % 3 steps:  prep data, run stats, plot results
esttime   = [1348, 1066, 372.6];   % each step's estimated comptime (s) per block

for p = 1:3
  starttime = tic;
  waitbar(sum(comptime(:),'omitnan')/sum(esttime.*size(freq,1)), wb, ...
    ['Preparing ' phases{p} ' data for wavelet decomposition']);
  
  if p == 1
    tones = 3:17;
  else
    tones = 1:15;
  end
  
  for tr = 1:numel(tones)
    %% define trial inputfile
    
    tn = tones(tr);   % trial number within phase
    
    inputfile = [datafolder 'wavelet' filesep num2str(ratT.ratnums(r)) ...
      filesep stimuli{1} num2str(tn) 'of' phases{p} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'waveletTFAfourier.mat'];
    
    %% load inputfile, if it exists
    
    if ~existfile_TEM(inputfile)
      warning(['Skipping tone ' num2str(tn) ' of ' phases{p} ...
        ' because inputfile (' inputfile(numel(datafolder):end) ') was not found.'])
      continue  % to next tone
    end
    
    freq{p,tr} = rmvlargefields_TEM(inputfile);
    wavlen = freq{p,tr}.cfg.wavlen;
    
    %% convert to powspctrm
    
    freq{p,tr} = ft_checkdata(freq{p,tr},'cmbrepresentation','sparsewithpow');
    
%     %% plot wavelet spectrograms
%     
%     cfg = [];
%     cfg.layout        = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
%     cfg.comment       = [stimuli{1} num2str(tn) 'of' phases{p}];
%     cfg.showscale     = 'no';
%     cfg.feedback      = 'no';
%     cfg.parameter     = 'powspctrm';
%     cfg.baseline      = [-inf -freq{p,tr}.cfg.wavlen(1)];
%     cfg.baselinetype  = 'db';
%     cfg.zlim          = [-10 10];
%     cfg.colormap      = jet;
%     fig = figure(sum(expected(1:(p-1)))+tn); clf; fig.WindowStyle = 'docked';
%     ft_multiplotTFR(cfg,freq{p,tr})
    
    %% db transform
    
    cfg = [];
    cfg.parameter = 'powspctrm';
    cfg.operation = '10*log10(x1)';
    
    freq{p,tr} = ft_math(cfg,freq{p,tr});
    
    assert(isequal(freq{p,tr}.dimord,freq{p,tr}.dimord,'chan_freq_time'))
    
    %% replace acquisition powspctrm time/freq bins including shock time w/ NaNs
    
    if p == 1 && tr > 10
      for f = 1:numel(freq{p,tr}.freq)
        badt = freq{p,tr}.time > 29.5 - wavlen(f) & ...
          freq{p,tr}.time < 30 + wavlen(f);
        freq{p,tr}.powspctrm(:,f,badt) = NaN;
      end
    end
    
    %% smooth & downsample the time axis
    
    smtfreq{p,tr} = freq{p,tr};
    smtfreq{p,tr}.time = -60:0.2:60;
    smtfreq{p,tr}.powspctrm = nan(size(freq{p,tr}.powspctrm,1), ...
      size(freq{p,tr}.powspctrm,2), numel(smtfreq{p,tr}.time));
    for t = 1:numel(smtfreq{p,tr}.time)
      tndx = abs(freq{p,tr}.time-smtfreq{p,tr}.time(t)) < ...
        mean(diff(smtfreq{p,tr}.time));
      smtfreq{p,tr}.powspctrm(:,:,t) = median(...  % to preserve sharp changes & avoid biasing by skew
        freq{p,tr}.powspctrm(:,:,tndx),3,'omitnan');
    end
  end
  
  %% update estimate of time to complete analysis
  
  comptime(p,1) = toc(starttime);
  esttime(1) = nanmean([esttime(1); comptime(p,1)]); % average into estimate of how long each block should take
end

%% run within-subject stats on power spectrograms

stat = cell(size(smtfreq,1),1);

for p = 1:size(smtfreq,1)
  %% make sure all trials were done
  
  if any(cellfun(@isempty,smtfreq(p,:)))
    warning(['Skipping ' phases{p} ' because not all inputfiles were found.'])
    continue  % to next blk
  end
  
  %% define & check for outputfile
  
  cfg = [];
  cfg.outputfile  = [datafolder 'wavSpecRegr' filesep num2str(ratT.ratnums(r)) ...
    filesep phases{p} '_ICA_' num2str(ratT.ratnums(r)) ...
    'stat_indepsamplesregrT_NPindiv_nonordered.mat'];
  
  if existfile_TEM(cfg.outputfile)
    stat{p} = rmvlargefields_TEM(cfg.outputfile);
  else
    starttime = tic;  % only time computation, not just loading files
    
    cfg.statistic         = 'ft_statfun_indepsamplesregrT';
    
    waitbar(sum(comptime(:),'omitnan')/sum(esttime.*size(smtfreq,1)), wb, ...
      ['Running ' cfg.statistic ' on ' phases{p} ...
      ' wavelet spectrograms for rat #' num2str(ratT.ratnums(r))]);
    
    cfg.method            = 'montecarlo';
    cfg.correctm          = 'cluster';
    cfg.clusteralpha      = 0.025;
    cfg.clusterstatistic  = 'maxsum';
    cfg.clusterthreshold  = 'nonparametric_individual';   % essential for reasonable thresholds!
    cfg.minnbchan         = 1;
    cfg.tail              = 0;
    cfg.clustertail       = 0;
    cfg.alpha             = 0.025;
    cfg.numrandomization  = 500;
    cfg.orderedstats      = 'no';  % essential for reasonable thresholds!
    cfg.neighbours        = neighbours;
    cfg.parameter         = 'powspctrm';
    
    ntrls = size(smtfreq,2);
    cfg.design  = 1:ntrls;
    
    cfg.ivar    = 1;  % uvar = ivar (between-UO)
    
    stat{p} = ft_freqstatistics(cfg, smtfreq{p,:});
    comptime(p,2) = toc(starttime);
    esttime(2) = nanmean([esttime(2); comptime(p,2)]); % average into estimate of how long each block should take
  end
end

%%% PICKING UP WAY TOO MANY TINY CLUSTERS, BUT I WON'T DEBUG NOW,
%%% other than trying non-ordered stats...

%% print & plot (top 10/nearly) significant correlations of spectrograms & trl#s

for p = find(~isempty(stat))'
  starttime = tic;
  waitbar(sum(comptime(:),'omitnan')/sum(esttime.*size(smtfreq,1)), wb, ...
    ['Plotting results of ' stat{p}.cfg.statistic ' on ' phases{p} ...
    ' wavelet spectrograms for rat #' num2str(ratT.ratnums(r))]);
  
  pos = [];
  if isempty(stat{p}.posclusters)
    pos.n = 0;
    pos.I = [];  % no index because there are no clusters
  else
    [pos.p,pos.I] = sort([stat{p}.posclusters.prob]);
    pos.n = find(pos.p > 0.025,1,'first') - 1;
  end
  neg = [];
  if isempty(stat{p}.negclusters)
    neg.n = 0;
    neg.I = [];  % no index because there are no clusters
  else
    [neg.p,neg.I] = sort([stat{p}.negclusters.prob]);
    neg.n = find(neg.p > 0.025,1,'first') - 1;
  end
  bestch = zeros(pos.n+neg.n+2,1);
  disp([newline 'Found clusters with significant positive (' ...
    num2str(pos.n) ') and negative (' num2str(neg.n) ')' newline ...
    'correlations with trial #s within ' phases{p} newline])
  trlns = nan(1,size(smtfreq,2));
    
  cfg =[];
  cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.feedback  = 'no';
  cfg.gridscale = 2*numel(stat{p}.label) + 1;
%   ft_clusterplot(cfg,stat{p});  % doesn't work unless freq or time is singleton

%% visualize positive correlation clusters

  for n = 1:(pos.n + 1)  % may plot one that's not considered significant
    if n > 10 || numel(pos.I) < n
      break  % out of for loop
    end
    cI = pos.I(n);  % cluster index
    I = find(stat{p}.posclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{p}.posclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat{p}.freq(min(f)) stat{p}.freq(max(f))];
    trange = [stat{p}.time(min(t)) stat{p}.time(max(t))];
    clustpowpertrl = nan(numel(I),size(smtfreq,2));   % aggregate cluster power over trials
    for tr = 1:numel(trlns)
      trlns(tr) = smtfreq{p,tr}.trialinfo(1,1);
      clustpowpertrl(:,tr) = smtfreq{p,tr}.powspctrm(I);
    end
    
    fig = figure(p*100+n); clf; fig.WindowStyle = 'docked';
    fig.PaperPositionMode = 'auto';
    % plot mean +/- std across trials for each chan/freq/timebin w/in cluster
    subplot(1,2,1); hold all
    X = repmat(trlns,size(clustpowpertrl,1),1);
    CC = corrcoef(X(:), clustpowpertrl(:));
    [pc,ErrorEst] = polyfit(X(:), clustpowpertrl(:), 3);   % fit cubic model
    pop_fit = polyval(pc,trlns,ErrorEst);
    plot(X(:),clustpowpertrl(:),'+', trlns,mean(clustpowpertrl),'-', ...
      trlns,pop_fit,'-'); 
    axis tight
    legend({'chan/time/freq bins','mean per trial','cubic fit'}, ...
      'Location','Best')
    
    title([strjoin(stat{p}.label(ch)) newline ...
      'have significant (p = ' num2str(stat{p}.posclusters(cI).prob) ...
      ') positive correlations (overall coeff = ' num2str(CC(2)) ')' newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'with trial #s within ' phases{p} ':'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat{p});
    
    print([figurefolder 'PosWavPowerCorr' num2str(n) phases{p} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_nonordered'], ...
      '-dpng','-r0')
    close(fig)
  end
  
  %% visualize negative correlation clusters
  
  for n = 1:(neg.n + 1) % may plot one that's not considered significant
    if n > 10 || numel(neg.I) < n
      break  % out of for loop
    end
    cI = neg.I(n);  % cluster index
    I = find(stat{p}.negclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{p}.negclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat{p}.freq(min(f)) stat{p}.freq(max(f))];
    trange = [stat{p}.time(min(t)) stat{p}.time(max(t))];
    clustpowpertrl = nan(numel(I),size(smtfreq,2));   % aggregate cluster power over trials
    for tr = 1:numel(trlns)
      clustpowpertrl(:,tr) = smtfreq{p,tr}.powspctrm(I);
    end
    
    fig = figure(p*100+n); clf; fig.WindowStyle = 'docked';
    fig.PaperPositionMode = 'auto';
    % plot mean +/- std across trials for each chan/freq/timebin w/in cluster
    subplot(1,2,1); hold all
    X = repmat(trlns,size(clustpowpertrl,1),1);
    CC = corrcoef(X(:), clustpowpertrl(:));
    [pc,ErrorEst] = polyfit(X(:), clustpowpertrl(:), 3);   % fit cubic model
    pop_fit = polyval(pc,trlns,ErrorEst);
    plot(X(:),clustpowpertrl(:),'+', trlns,mean(clustpowpertrl),'-', ...
      trlns,pop_fit,'-');
    axis tight
    legend({'chan/time/freq bins','mean per trial','cubic fit'}, ...
      'Location','Best')
    
    title([strjoin(stat{p}.label(ch)) newline ...
      'have significant (p = ' num2str(stat{p}.negclusters(cI).prob) ...
      ') negative correlations (overall coeff = ' num2str(CC(2)) ')' newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'with trial #s within ' phases{p} ':'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat{p});
    
    print([figurefolder 'NegWavPowerCorr' num2str(n) phases{p} '_ICA_' ...
      num2str(ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_nonordered'], ...
      '-dpng','-r0')
    close(fig)
  end
  % plot stat
  fig = figure(p*100); clf; fig.WindowStyle = 'docked';
  cfg=[];
  cfg.channel         = mode(bestch(bestch ~= 0));
  if isempty(cfg.channel);    cfg.channel = ratT.mPFC{r};     end
  cfg.zlim            = quantile(stat{p}.stat(:),[0.025 0.975]);
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'outline';
  cfg.feedback        = 'no';
  plotFTmatrix_TEM(cfg,stat{p});
  title(['Correlations with ' phases{p} ' Trial #s'])
  
  fig.PaperPositionMode = 'auto';
  print([figurefolder 'WavPowerCorrSpectrogram_' phases{p} '_ICA_' ...
    num2str(ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_nonordered'], ...
    '-dpng','-r0')
  close(fig)
  
  comptime(p,3) = toc(starttime);
  esttime(3) = nanmean([esttime(3); comptime(p,3)]); % average into estimate of how long each block should take
end
output = comptime;
close(wb);
end
