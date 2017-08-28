function [output] = do_SpecBehavRegr_OrigFear_TEM( spectype, r )
% DO_SPECBEHAVREGR_ORIGFEAR_TEM tests 4 linear trends btwn spcgrm & behaviors
%
%   This function is for within-subject visualization & stats using
%   ft_statfun_indepsamplesregrT on any spectrograms (specified by spectype).
%
%   Depends on global variables defined in info_origfear.
%
% written 8/28/17 by Teresa E. Madsen, Ph.D.

%% import global metadata structure

global exptMeta

if isempty(exptMeta);   info_origfear;   end

%% check inputs & assign defaults

if nargin == 0  % like when I just hit "Run and Time" in the Editor tab
  spectype  = 'piWav';  % close to FT default wavelet params, but using pi for integer # of cycles, etc.
  r         = 1;        % poster rat
end

%% create waitbar

wb = waitbar(0, ['Preparing to run SpecBehavRegr on rat #' ...
  num2str(exptMeta.ratT.ratnums(r))]);

%% prepare_neighbours determines what sensors may form clusters

neighbfile = [exptMeta.configfolder 'neighb_' exptMeta.ratT.MWA{r} '_' ...
  exptMeta.ratT.side{r} '.mat'];

if existfile_TEM(neighbfile)
  load(neighbfile)
else
  cfg = [];
  cfg.method        = 'distance';
  cfg.neighbourdist = 0.5;  % mm
  cfg.elecfile      = [exptMeta.configfolder 'elec_' exptMeta.ratT.MWA{r} ...
    '_' exptMeta.ratT.side{r} '.mat'];
  neighbours        = ft_prepare_neighbours(cfg);
  save(neighbfile,'neighbours')
end
if any(cellfun(@numel,{neighbours(:).neighblabel}) < 3) || ...
    any(cellfun(@numel,{neighbours(:).neighblabel}) > 5)
  warning('unexpected # of neighbors')
  cfg = [];
  cfg.neighbours = neighbours;
  cfg.layout = [exptMeta.configfolder 'layout_' exptMeta.ratT.MWA{r} '_' ...
    exptMeta.ratT.side{r} '.mat'];
  ft_neighbourplot(cfg)
  keyboard
end

%% load operant count BDA tones and convert to BSR

load([exptMeta.datafolder 'preprocBehav' filesep 'AllRatsBDAtones.mat']);

BSR = (cntBDAtones{r}(:,1) - cntBDAtones{r}(:,2)) ...
  ./ (cntBDAtones{r}(:,1) + cntBDAtones{r}(:,2)); %#ok<USENS> loaded from file
% if no operant behavior before or during tone, consider it complete suppression
BSR(isnan(BSR)) = 1;
% if operant behavior increases in response to tone, consider it no suppression
BSR(BSR < 0) = 0;

%% loop through 6 blocks:  begin & end of each recording
% run each block all the way through, then clear memory to avoid overload

comptime  = nan(numel(exptMeta.blksof7names),1);
esttime   = 1200;     % estimated comptime (s) per block
% esttime = nanmean(comptime,1);  % average of past calculations

for b = 1:numel(exptMeta.blksof7names)
  starttime = tic;
  waitbar(b/numel(exptMeta.blksof7names), wb, ['Preparing ' ...
    exptMeta.blksof7names{b} ' ' spectype ' specs for regrT analysis']);
  
  p = ceil(b/2);  % convert block to phase
  
  if rem(b,2) == 1  % odd #s = beginning of each recording
    tones = 1:exptMeta.expected(p)-8;            % 1st 7-9 of each recording
  else              % even #s = end of each recording
    tones = exptMeta.expected(p)-6:exptMeta.expected(p)-1;  % last 6 of each recording, except the very last
  end
  
  freq  = cell(numel(tones),1);   % 7-10 tones per block
  
  for tr = 1:numel(tones)   % trial # within block
    %% define trial's neural data inputfile
    
    tn = tones(tr);   % trial # within phase
    
    inputfile = [exptMeta.datafolder spectype filesep num2str(exptMeta.ratT.ratnums(r)) ...
      filesep exptMeta.stimuli{1} num2str(tn) 'of' exptMeta.abbr{p} '_raw_' ...
      num2str(exptMeta.ratT.ratnums(r)) spectype 'TFApow_dB_smoothT_' ...
      strrep(num2str(twin),'.','_') 'x' strrep(num2str(tshift),'.','_') '.mat'];   
    
    %% load dB transformed & time-smoothed inputfile, if it exists
    
    if ~existfile_TEM(inputfile1)
      warning(['Skipping tone ' num2str(tn) ' of ' exptMeta.phases{p} ...
        ' because inputfile (' inputfile(numel(exptMeta.datafolder):end) ...
        ') was not found.'])
      continue  % to next tone
    end
      
    freq{tr} = rmvlargefields_TEM(inputfile);
    
      
    end
    
    %% check for NaNs
    
    if any(isnan(freq{tr}.powspctrm(:))) && ... 	% when there are any NaNs, but it's
        ~(tn == 12 && (r == 1 || r == 9))   % not either of these known exceptions
      warning('NaNs in converted powspctrm')
      figure; plotFTmatrix_TEM(struct('zlim','zeromax'),freq{tr})
      keyboard  % pause to verify
    end
    
    %% replace acq powspctrm time/freq bins including shock artifact w/ NaNs
    
    if b == 2
      maxbadt = freq{tr}.time > 29 & freq{tr}.time < 34;   % so random noise far from shock won't be included in artifact
      minbadt = freq{tr}.time > 29.5 & freq{tr}.time < 30;   % actual shock time
      % take median across channels of median across frequencies, omitting NaNs so
      % we can see what's going on (i.e., clipping) in higher frequencies while
      % lower are still masked, base threshold on outliers outside of any masking
      medianPow = squeeze(median(median(freq{tr}.powspctrm,1,'omitnan'),2,'omitnan'));
      [muhat,sigmahat] = normfit(medianPow(~maxbadt));
      NonShkPowRange = [muhat - 4*sigmahat, muhat + 4*sigmahat];
      badt = minbadt(:) | (maxbadt(:) & (medianPow(:) < NonShkPowRange(1) | ...
        medianPow(:) > NonShkPowRange(2)));
      % fig = figure; fig.WindowStyle = 'docked'; hold all;
      % plot(freq{tr}.time(~badt),medianPow(~badt),'b.',freq{tr}.time(badt),medianPow(badt),'r+')
      SSbadt = [find(badt,1,'first') find(badt,1,'last')];  % start stop samples
      if (diff(SSbadt)+1)/sum(badt) >= 2  % more than 1/2 of this time is not really artifact
        warning('discontinuity in detected clipping artifact')
        keyboard  % decide how to deal with this
      end
      for f = 1:numel(freq{tr}.freq)   % lower freqs set maxbadt for higher
        artStart = nearest(freq{tr}.time,freq{tr}.time(SSbadt(1)) - wavlen(f)/2);
        artEnd = nearest(freq{tr}.time,freq{tr}.time(SSbadt(2)) + wavlen(f)/2);
        freq{tr}.powspctrm(:,f,artStart:artEnd) = NaN;
      end
    end
    
    %% reduce time axis to 3s windows shifting by 0.3s
    
    
    
    %     %% plot wavelet spectrograms
    %
    %     cfg = [];
    %     cfg.layout        = [exptMeta.configfolder 'layout_' exptMeta.ratT.MWA{r} '_' exptMeta.ratT.side{r} '.mat'];
    %     cfg.comment       = [exptMeta.stimuli{1} num2str(tn) 'of' exptMeta.phases{p}];
    %     cfg.showscale     = 'no';
    %     cfg.feedback      = 'no';
    %     cfg.parameter     = 'powspctrm';
    %     cfg.baseline      = [-inf -freq{tr}.cfg.wavlen(1)];
    %     cfg.baselinetype  = 'db';
    %     cfg.zlim          = [-10 10];
    %     cfg.colormap      = jet;
    %     fig = figure(sum(exptMeta.expected(1:(p-1)))+tn); clf; fig.WindowStyle = 'docked';
    %     ft_multiplotTFR(cfg,freq{tr})
  end
  
  %% make sure all trials' data were prepared
  
  omit = cellfun(@isempty,freq);
  if sum(omit) > 1 || sum(~omit) < 5
    warning([exptMeta.blksof7names{b} ' only has ' num2str(sum(~omit)) ' trials'])
    if sum(~omit) == 0
      warning(['skipping ' exptMeta.blksof7names{b} ' for rat # ' num2str(exptMeta.ratT.ratnums(r))])
      continue  % to next block
    end
    keyboard
  end
  
  %% define & check for outputfile
  
  cfg = [];
  cfg.statistic         = 'ft_statfun_indepsamplesregrT';
  cfg.method            = 'montecarlo';
  cfg.correctm          = 'cluster';
  cfg.clusteralpha      = 0.025;
  cfg.clusterstatistic  = 'maxsum';
  cfg.clusterthreshold  = 'nonparametric_individual';   % essential for reasonable thresholds!
  cfg.orderedstats      = 'yes';  % essential for reasonable thresholds!
  cfg.minnbchan         = 2;
  cfg.tail              = 0;
  cfg.clustertail       = 0;
  cfg.alpha             = 0.025;
  cfg.numrandomization  = 500;
  cfg.neighbours        = neighbours;
  cfg.parameter         = 'powspctrm';
  
  % regress spectrogram of each tone with BSR to the *NEXT* tone
  cfg.design  = BSR(tones(~omit) + 1 + sum(exptMeta.expected(1:p-1)));
  cfg.ivar    = 1;  % uvar = ivar (between-UO)
  
  cfg.outputfile  = [exptMeta.datafolder 'SpecBehavRegr' filesep ...
    num2str(exptMeta.ratT.ratnums(r)) filesep exptMeta.blksof7names{b} ...
    '_raw_' num2str(exptMeta.ratT.ratnums(r)) spectype 'vNextTrlBSR_stat' ...
    erase(cfg.statistic,'ft_statfun') '.mat'];
  if isfield(cfg,'clusterthreshold') && ...
      strcmp(cfg.clusterthreshold,'nonparametric_individual')
    cfg.outputfile = strrep(cfg.outputfile,'.mat','_NPindiv.mat');
  end
  if isfield(cfg,'orderedstats') && istrue(cfg.orderedstats)
    cfg.outputfile = strrep(cfg.outputfile,'.mat','_ordered.mat');
  end
  
  %% run stat test

  if existfile_TEM(cfg.outputfile)
    stat = rmvlargefields_TEM(cfg.outputfile);
  else
    waitbar(sum(comptime(:),'omitnan')/sum(esttime.*size(freq,1)), wb, ...
      ['Running ' erase(cfg.statistic,'ft_statfun_') ' on ' exptMeta.blksof7names{b} ...
      ' ' spectype ' vs. behavior for rat #' num2str(exptMeta.ratT.ratnums(r))]);
    
    stat = ft_freqstatistics(cfg, freq{~omit});
  end
  
  %% print & plot (top 10/nearly) significant correlations of spectrograms & trl#s
  
  waitbar(sum(comptime(:),'omitnan')/sum(esttime.*size(freq,1)), wb, ...
    ['Plotting results of ' stat.cfg.statistic ' on ' exptMeta.blksof7names{b} ...
    ' wavelet spectrograms for rat #' num2str(exptMeta.ratT.ratnums(r))]);
  
  pos = [];
  if isempty(stat.posclusters)
    pos.n = 0;
    pos.I = [];  % no index because there are no clusters
  else
    [pos.p,pos.I] = sort([stat.posclusters.prob]);
    pos.n = find(pos.p > 0.025,1,'first') - 1;
  end
  neg = [];
  if isempty(stat.negclusters)
    neg.n = 0;
    neg.I = [];  % no index because there are no clusters
  else
    [neg.p,neg.I] = sort([stat.negclusters.prob]);
    neg.n = find(neg.p > 0.025,1,'first') - 1;
  end
  bestch = zeros(pos.n+neg.n+2,1);
  disp([newline 'Found clusters with significant positive (' ...
    num2str(pos.n) ') and negative (' num2str(neg.n) ')' newline ...
    'correlations with trial #s within ' exptMeta.blksof7names{b} newline])
  
  cfg =[];
  cfg.layout = [exptMeta.configfolder 'layout_' exptMeta.ratT.MWA{r} '_' exptMeta.ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.feedback  = 'no';
  cfg.gridscale = 2*numel(stat.label) + 1;
  %   ft_clusterplot(cfg,stat);  % doesn't work unless freq or time is singleton
  
  %% visualize positive correlation clusters
  
  for n = 1:(pos.n + 1)  % may plot one that's not considered significant
    if n > 10 || numel(pos.I) < n
      break  % out of for loop
    end
    cI = pos.I(n);  % cluster index
    I = find(stat.posclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat.posclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat.freq(min(f)) stat.freq(max(f))];
    trange = [stat.time(min(t)) stat.time(max(t))];
    trlns = nan(1,size(freq,2));
    clustpowpertrl = nan(numel(I),size(freq,2));   % aggregate cluster power over trials
    for tr = find(~cellfun(@isempty,freq(:)))
      trlns(tr) = freq{tr}.trialinfo(1,1);
      clustpowpertrl(:,tr) = freq{tr}.powspctrm(I);
    end
    clustpowpertrl(:,isnan(trlns)) = [];
    trlns(isnan(trlns)) = [];
    
    fig = figure(b*100+n); clf; fig.WindowStyle = 'docked';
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
    
    title([strjoin(stat.label(ch)) newline ...
      'have significant (p = ' num2str(stat.posclusters(cI).prob) ...
      ') positive correlations (overall coeff = ' num2str(CC(2)) ')' newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'with trial #s within ' exptMeta.blksof7names{b} ':'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat);
    
    print([figurefolder 'PosWavPowerCorr' num2str(n) exptMeta.blksof7names{b} '_raw_' ...
      num2str(exptMeta.ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_ordered'], ...
      '-dpng','-r0')
    %     close(fig)
  end
  
  %% visualize negative correlation clusters
  
  for n = 1:(neg.n + 1) % may plot one that's not considered significant
    if n > 10 || numel(neg.I) < n
      break  % out of for loop
    end
    cI = neg.I(n);  % cluster index
    I = find(stat.negclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat.negclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat.freq(min(f)) stat.freq(max(f))];
    trange = [stat.time(min(t)) stat.time(max(t))];
    trlns = nan(1,size(freq,2));
    clustpowpertrl = nan(numel(I),size(freq,2));   % aggregate cluster power over trials
    for tr = find(~cellfun(@isempty,freq(:)))
      trlns(tr) = freq{tr}.trialinfo(1,1);
      clustpowpertrl(:,tr) = freq{tr}.powspctrm(I);
    end
    clustpowpertrl(:,isnan(trlns)) = [];
    trlns(isnan(trlns)) = [];
    
    fig = figure(b*100+n); clf; fig.WindowStyle = 'docked';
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
    
    title([strjoin(stat.label(ch)) newline ...
      'have significant (p = ' num2str(stat.negclusters(cI).prob) ...
      ') negative correlations (overall coeff = ' num2str(CC(2)) ')' newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s' newline ...
      'with trial #s within ' exptMeta.blksof7names{b} ':'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat);
    
    print([figurefolder 'NegWavPowerCorr' num2str(n) exptMeta.blksof7names{b} '_raw_' ...
      num2str(exptMeta.ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_ordered'], ...
      '-dpng','-r0')
    %     close(fig)
  end
  
  %% plot stat
  
  fig = figure(b*100); clf; fig.WindowStyle = 'docked';
  cfg=[];
  cfg.channel         = mode(bestch(bestch ~= 0));
  if isempty(cfg.channel);    cfg.channel = exptMeta.ratT.mPFC{r};     end
  cfg.zlim            = quantile(stat.stat(:),[0.025 0.975]);
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'outline';
  cfg.feedback        = 'no';
  plotFTmatrix_TEM(cfg,stat);
  title(['Correlations with ' exptMeta.blksof7names{b} ' Trial #s'])
  
  fig.PaperPositionMode = 'auto';
  print([figurefolder 'WavPowerCorrSpectrogram_' exptMeta.blksof7names{b} '_raw_' ...
    num2str(exptMeta.ratT.ratnums(r)) 'stat_indepsamplesregrT_NPindiv_ordered'], ...
    '-dpng','-r0')
  %   close(fig)
  
  comptime(b) = toc(starttime);
end   % for each block

%% clean up

output = comptime;
close(wb);

end   % function
