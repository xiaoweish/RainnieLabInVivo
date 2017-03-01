%% Calculate raw spectrograms & coherograms using mtmfft in moving windows

CleanSlate  % provides a clean slate to start working with new data/scripts

info_origfear   % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = false;   % to ignore & overwrite old files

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
  
  %% select channels
  
  if ~ratT.finalch(r)
    [~, count] = artifact_nan(data);   % count NaNs on each channel
    fig = figure(r);  clf;  fig.WindowStyle = 'docked';
    imagesc(count,[0 6000]);  title(ratT.ratnums(r));   ylabel('Trials');
    xticks(1:numel(data.label));  xticklabels(data.label);
    for a = 1:numel(regions)
      % also look at wavelet spectrograms for fear patterns
      bestchs(r).(regions{a}) = {input(['What is the best ' region ...
        ' channel?  '],'s')}; %#ok<SAGROW> preallocated in info_origfear
    end
  end
  
  cfg = [];
  cfg.channel = ratT(r,end-1:end);

  data2ch = ft_selectdata(cfg, data);
  data2ch.label = regions;  % rename each channel according to its region,
  % necessary to later average across rats
  
  %% mark & remove artifacts
  
  cfg = [];
  cfg.artfctdef.nan.artifact  = artifact_nan(data2ch);
  cfg.artfctdef.reject        = 'partial';
  cfg.artfctdef.minaccepttim  = min(mtmc.t_ftimwin);
  cfg.outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Best2LFP_SubTrialData_z' num2str(zthresh) '_clip' num2str(cthresh) ...
    '_' num2str(ratT.ratnums(r)) '.mat'];
  
  data2ch = ft_rejectartifact(cfg,data2ch);
  
  %% calculate baseline separately
  
  sel.latency = [tstart tend];  % have to make separate call to ft_selectdata because latency is forbidden in ft_freqanalysis
    sel.trials = data.trialinfo(:,2) == 0; % wherever there's no stimulus type

    tmpdat = alt_selectdata(sel, data);   % approx 4 hours per rat?
%     tmpdat = ft_selectdata(sel, data);  % each call takes 6s, so this would take 24 hours per rat!
    % most time spent on repeated calls to unique, intersect, ismember, &
    % union, which can all be avoided by selecting data manually
    
    cfg.channel = tmpdat.label(~any(isnan([tmpdat.trial{:}]),2));
    
    if ~isempty(cfg.channel)
      freqwin = ft_freqanalysis(cfg, tmpdat);
      if isempty(freqBL) && ~all(isnan(freqwin.powspctrm(:)))
        freq = freqwin;
        dbstop
      end
    else
      dbstop
    end
  
  %% save spectrogram
  
  save([datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'], freq);
  
  %% calculate all tone trials together
  
  nwins = floor(range(wav.toi)/mtm.movwin(2));
  freq = struct();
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