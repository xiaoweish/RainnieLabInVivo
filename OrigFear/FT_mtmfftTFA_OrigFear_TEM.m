%% Calculate raw spectrograms & coherograms using mtmfft in moving windows

CleanSlate  % provides a clean slate to start working with new data/scripts

info_origfear   % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = true;    % to ignore & overwrite old files

errlog = cell(size(ratT,1),numel(allchs));   % MEs saved w/in tr# cells

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %% define inputfile
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' num2str(zthresh) '_clip' num2str(cthresh) ...
    '_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
  
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ...
      ' because ' inputfile ' was not found.'])
    continue
  end
  
  %% load input data (all channels, tone trials, artifacts replaced with nans)
  
  disp(['Loading allch data for rat #' num2str(ratT.ratnums(r))])
  S = load(inputfile,'data');
  data = S.data;
  S = [];   % use empty set instead of clearvars inside parfor loop
  
  %% define baseline outputfile
  
  outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
  
  %% check if it exists
  
  if exist(outputfile,'file') && ~redo
    errlog{r,sum(expected)} = ['mtmfftTFA already calculated for Rat #' ...
      num2str(ratT.ratnums(r)) '''s Baseline. Skipping.'];
    warning(errlog{r,sum(expected)})
  else
    waitbar((r-0.9)/size(ratT,1), h, ...
      ['Preparing baseline data for rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
    
    %% restructure into moving windows as trials
    
    cfg = [];
    cfg.trials  = data.trialinfo(:,2) == 0;  % wherever there's no stimulus
    cfg.length  = movwin(1);
    cfg.overlap = (movwin(1)-movwin(2))/movwin(1);
    
    tmpdat = ft_redefinetrial(cfg, data);
    
    %% for baseline only, reject trials with any artifacts, keep 1st 1000
    
    badtrls = cellfun(@(x) any(isnan(x(:))), tmpdat.trial);
    keeptrls = find(~badtrls,1000,'first');
    if numel(keeptrls) < 1000   % bad channel(s) may need to be removed
      error('fewer than 1000 artifact-free windows present in baseline data')
    end
    
    %% calculate baseline separately
    
    cfg = mtmf;
    freq = ft_freqanalysis(cfg, tmpdat);
    freq.time = cellfun(@median, tmpdat.time);
    freq.dimord = strrep(freq.dimord,'rpt','time');
    
    %% save spectrogram
    
    save([datafolder num2str(ratT.ratnums(r)) filesep ...
      'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'], freq);
  end
  
  %% trim tone-trials to core 90s + 1 window length
  
  cfg = [];
  cfg.trials = data.trialinfo(:,2) == 1;   % wherever there's a CS+
  cfg.toilim = [smtoi(1)-movwin(1)/2 smtoi(end)+movwin(1)/2];
  
  tmpdat = ft_redefinetrial(cfg, data);
  
  %% restructure into moving windows as trials
  
  cfg = [];
  cfg.length  = movwin(1);
  cfg.overlap = (movwin(1)-movwin(2))/movwin(1);
  
  tmpdat = ft_redefinetrial(cfg, tmpdat);
  
  %% append window time to trialdata
  
  tmpdat.trialinfo(:,end+1) = cellfun(@median, tmpdat.time);
  
  %% calculate all tone trials together
  
  nwins = floor(range(wav.toi)/mtm.movwin(2));
  freq = struct([]);
  h = waitbar(0, ['Calculating Trial Spectrograms for rat #' ...
    num2str(ratT.ratnums(r))]);
  for twin = 1:nwins
    tstart = wav.toi(1) - mtm.movwin(1)/2 + (twin-1)*mtm.movwin(2);
    tend = tstart + mtm.movwin(1);
    sel.latency = [tstart tend];  % have to make separate call to ft_selectdata because latency is forbidden in ft_freqanalysis
    sel.trials = data.trialinfo(:,2) == 1;   % wherever there's a CS+
    
    tmpdat = alt_selectdata(sel, data);
    %     tmpdat = ft_selectdata(sel, data);  % each call takes 6s, so this would take 24 hours per rat!
    % most time spent on repeated calls to unique, intersect, ismember, &
    % union, which can all be avoided by selecting data manually
    
    cfg.channel = tmpdat.label(~any(isnan([tmpdat.trial{:}]),2));
    
    if ~isempty(cfg.channel)
      freqwin{twin} = ft_freqanalysis(cfg, tmpdat);
      
      if all(isnan(freqwin{twin}.powspctrm(:)))
        error('freq.powspctrm is all NaNs');
      end
    end
    
    waitbar(twin/nwins);
  end
  close(h);
  
  %% merge all windows into one spectrogram
  
  cfg = [];
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllTones' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
  
  freq = ft_appendfreq(cfg, freqwin); % will merge as rpt, need to restore time axis
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,ch}{tr} = ME;
  %       end
end