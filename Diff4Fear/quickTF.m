%% quick fix & TF analysis

info_diff4fear            % load all background info (filenames, etc)

foi = [];
for pow = 0:6   % linearly spaced frequencies between powers of 2
  foi = unique([foi linspace(2^pow,2^(pow+1),pow+3)]);
end

tapsmofrq = diff(foi);          % smooth each band by distance to next
foi = foi(1:numel(tapsmofrq));  % omit extra frequency
t_ftimwin = 2./tapsmofrq;       % for 3 tapers (K=3), T=2/W
toi = -30:min(t_ftimwin)/2:60;  % time windows overlap by at least 50%

%% select rat, trials, & channels

load([datafolder 'Diff4Fear_autoart_nancnt.mat']);

r = 3; p = 3; 
t = 3;  % how many tones to use from beginning of phase

% Tone-triggered trials with artifacts removed individually from each
  % channel by replacing with NaNs
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllCleanLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
  %% load data
  
  load(inputfile);
  
  %% minimize trial size
  
  cfg         = [];
  cfg.trials  = find(data.trialinfo(:,1) > 0);
  cfg.toilim  = [min(toi)-max(t_ftimwin) max(toi)+max(t_ftimwin)];
  
  data = ft_redefinetrial(cfg, data);
  
  %% select channels & trials, just to keep this short for now
  
  trials = find(data.trialinfo(:,3) == p & data.trialinfo(:,1) <= t);
  trlnancnt = NaN(numel(data.label),numel(trials));
  for tr = 1:numel(trials)
    trlnancnt(:,tr) = sum(isnan(data.trial{trials(tr)}),2);
  end
  [~,chI] = sort(sum(trlnancnt,2));
  
for ch = chI'
  %% select channel
  
  cfg = [];
  cfg.channel     = data.label{ch};
  
  data1ch = ft_selectdata(cfg,data);
  
  %% mark NaNs as artifacts
  
  
  
  %% parse into subtrials to remove them, then resave single channel data
  
  %% calculate spectrogram
  
  cfg             = [];
  
  cfg.method      = 'mtmconvol';
  cfg.output      = 'pow';
  cfg.keeptrials  = 'yes';
  cfg.trials      = trials;
  cfg.channel     = data.label{ch};
  
  cfg.foi         = foi;
  cfg.tapsmofrq   = tapsmofrq;
  cfg.t_ftimwin   = t_ftimwin;
  cfg.toi         = toi;
  cfg.pad         = 'nextpow2';
  
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    '1st' num2str(t) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
    data.label{ch} 'Spectrogram.mat'];
  
  freq = ft_freqanalysis(cfg,data);
  
  if ~any(any(any(~isnan(freq.powspctrm))))
    error('Only NaNs output from freqanalysis');
  end
  
  %% plot spectrogram
  
  
end
  