%% Calculate baseline spectrograms and coherograms for each rat

info_diff4fear            % load all background info (filenames, etc)

foi = [];
for pow = 0:6   % linearly spaced frequencies between powers of 2
  foi = unique([foi linspace(2^pow,2^(pow+1),pow+3)]);
end

tapsmofrq = diff(foi);          % smooth each band by distance to next
foi = foi(1:numel(tapsmofrq));  % omit extra frequency
t_ftimwin = 2./tapsmofrq;       % for 3 tapers (K=3), T=2/W
toi = -30:min(t_ftimwin)/2:60;  % time windows overlap by at least 50%

plt       = false;           % whether or not to plot spec/coherograms

%% full loop

for r = 1:size(ratT,1)
  outputfile = [datafolder 'SpecCoherograms_' ...
    num2str(ratT.ratnums(r)) 'Baseline.mat'];
  
  if exist(outputfile,'file')
    disp(['Baseline data for Rat # ' num2str(ratT.ratnums(r)) ...
      ' already analyzed! Skipping.']);
    continue
  end
  
  %% gather baseline data
  % Tone-triggered trials with artifacts removed individually from each
  % channel by replacing with NaNs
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
  
  %% calculate baseline spectra & coherence
  
  disp(['Calculating baseline spectra & coherence for Rat # ' ...
    num2str(ratT.ratnums(r))]);
  
  cfg             = [];
  
  cfg.method      = 'mtmconvol';
  cfg.output      = 'powandcsd';
  cfg.keeptrials  = 'no';
  cfg.trials      = 1;
  
  cfg.foi         = foi;
  cfg.tapsmofrq   = tapsmofrq;
  cfg.t_ftimwin   = t_ftimwin;
  
  % time windows overlap by at least 50%
  cfg.toi         = data.time{1}(1):min(t_ftimwin)/2:0;
  
  cfg.pad         = 'nextpow2';
  cfg.outputfile  = outputfile;
  
  freq = ft_freqanalysis(cfg,data);
  
  if ~any(any(any(~isnan(freq.powspctrm))))
    error('Only NaNs output from freqanalysis');
  end
  %% plot, if desired
  
  if plt
    %% calculate coherence
    
    for i = 1:size(freq.labelcmb,1) %#ok<UNRCH> set in first cell
      % find 1st ch index
      indx1 = strcmp(freq.labelcmb(i,1),freq.label);
      
      % find 2nd ch index
      indx2 = strcmp(freq.labelcmb(i,2),freq.label);
      
      freq.coherence(i,:,:) = abs(freq.crsspctrm(i,:,:)./ ...
        sqrt(freq.powspctrm(indx1,:,:).* ...
        freq.powspctrm(indx2,:,:)));
    end
    
    %% display raw spectrograms
    
    cfg             = [];
    
    cfg.parameter   = 'powspctrm';
    cfg.layout      = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
    
    figure;
    ft_multiplotTFR(cfg, freq);
    colormap(jet);
    xlabel('Time from 1st Tone Onset (seconds)');
    ylabel('Frequency (Hz)');
    
    title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Power']);
    print([figurefolder num2str(ratT.ratnums(r)) ...
      'BaselineSpectrograms'],'-dpng');
    
    %% display raw coherograms
    
    cfg.parameter   = 'coherence';
    
    figure;
    ft_multiplotTFR(cfg, freq);
    colormap(jet);
    xlabel('Time from 1st Tone Onset (seconds)');
    ylabel('Frequency (Hz)');
    
    title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Coherence']);
    print([figurefolder num2str(ratT.ratnums(r)) ...
      'BaselineCoherograms'],'-dpng');
  end
end