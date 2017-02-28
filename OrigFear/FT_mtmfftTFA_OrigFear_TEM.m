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
  
  %% calculate baseline separately
  
  for twin = 1:floor((range(wav.BLtoi)-mtm.movwin(1))/mtm.movwin(2))
    tstart = wav.BLtoi(1) + (twin-1)*mtm.movwin(2);
    tend = tstart + mtm.movwin(1);
    mtm.latency = [tstart tend];
    mtm.trials = data.trialinfo(:,2) == 0; % wherever there's no stimulus type
  
    freqBLwin{twin} = ft_freqanalysis(mtm, data);
  end
  
  %% merge all windows into one spectrogram
  
  cfg = [];
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
  
  freqBL = ft_appendfreq(cfg,freqwin); % will merge as rpt, need to restore time axis
  
  %% calculate all tone trials together
  
  for twin = 1:floor(range(wav.toi)/mtm.movwin(2))
    tstart = wav.toi(1) - mtm.movwin(1)/2 + (twin-1)*mtm.movwin(2);
    tend = tstart + mtm.movwin(1);
    mtm.toilim = [tstart tend]; % 1st & last windows will center on these times
    mtm.trials = data.trialinfo(:,2) == 1;   % wherever there's a CS+
    
    freqwin = ft_freqanalysis(mtm, data);
  end
  
  %% merge all windows into one spectrogram
  
  cfg = [];
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllTones' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
  
  freq = ft_appendfreq(cfg, freqwin);
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,ch}{tr} = ME;
  %       end
end