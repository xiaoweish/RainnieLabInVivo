%% Calculate raw spectrograms and coherograms for each trial

info_diff4fear            % load all background info (filenames, etc)

foi = 1.05.^(0:27);        % freqs from 1-150 Hz progressing up by 5% each
tapsmofrq = foi/5;              % smooth each band by +/- 5%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
  tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;       % for 3 tapers (K=3), T=2/W
toi = -30:min(t_ftimwin)/2:60;  % time windows overlap by at least 50%
errcnt = 0;                     % error count
errloc = [];                    % error location (r,p,t,s)
trials = cell(2,1);             % partial trials for each CS+ & CS- tone

%% use try-catch when running unsupervised batches

for r = 1:size(ratT,1)
  % Tone-triggered trials with artifacts removed (except for fake
  % tone on/off artifacts).  Best for spectrograms & coherograms.
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllCleanLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' inputfile ...
      ' was not found. Run FT_AutoArtReject_Diff4Fear_TEM.m first.'])
    continue
  end
  
  %% load data
  
  load(inputfile);
  
  %% calculate spectrograms & coherograms
  
  cfg             = [];
  
  cfg.method      = 'mtmconvol';
  cfg.output      = 'powandcsd';
  cfg.keeptrials  = 'yes';
  
  cfg.foi         = foi;
  cfg.tapsmofrq   = tapsmofrq;
  cfg.t_ftimwin   = t_ftimwin;
  cfg.toi         = toi;
  cfg.pad         = 'nextpow2';
  
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'SpecCoherograms_' num2str(ratT.ratnums(r)) '.mat'];
  
  freq = ft_freqanalysis(cfg,data);
  
  if ~any(any(any(~isnan(freq.powspctrm))))
    error('Only NaNs output from freqanalysis');
  end
end