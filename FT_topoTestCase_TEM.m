%% time-freq analysis of 200's 1st recall trial (raw) w/ topographic plot

close all; clearvars; clc;  % clean slate

info_fear               % load all background info (filenames, etc)

foi = 1.05.^(-6:95);   % freqs from 0.75-100 Hz progressing up by 5% each
tapsmofrq = foi/20;             % smooth each band by +/- 5%
for f = find(tapsmofrq < 0.5)   % don't care about narrower bands than this
  tapsmofrq(f) = 0.5;           % keeps time windows under 4 seconds
end
t_ftimwin = 2./tapsmofrq;         % for 3 tapers (K=3), T=2/W
toi = -30:min(t_ftimwin)/2:60;    % time windows overlap by at least 50%
errcnt = 0;                       % error count
errloc = [];                      % error location (r,p,t)

r = 1;  % Rat #200
p = 2;  % Recall
t = 1;  % Trial #1

%% calculate raw spectrograms & coherogram

% Raw LFP data divided into long, non-overlapping tone-triggered trials
inputfile = [datafolder 'RawLFPTrialData_' int2str(ratT.ratnums(r)) ...
  phases{p} '.mat'];

load(inputfile);

trials = find(data.trialinfo(:,1) == t);

cfg             = [];

cfg.method      = 'mtmconvol';
cfg.output      = 'powandcsd';
cfg.keeptrials  = 'no';
cfg.trials      = trials;

cfg.foi         = foi;
cfg.tapsmofrq   = tapsmofrq;
cfg.t_ftimwin   = t_ftimwin;
cfg.toi         = toi;
cfg.pad         = 'nextpow2';

cfg.outputfile  = [datafolder 'SpecCoherograms_' ...
  int2str(ratT.ratnums(r)) phases{p} int2str(t) 'raw.mat'];

freq = ft_freqanalysis(cfg,data);

%% calculate coherence

% translate channel names into indices
indx = NaN(size(freq.labelcmb));

for i = 1:size(freq.labelcmb,1)
  % find 1st ch index
  indx(i,1) = find(strcmp(freq.labelcmb(i,1),freq.label));
  
  % find 2nd ch index
  indx(i,2) = find(strcmp(freq.labelcmb(i,2),freq.label));
end

% preallocate space
freq.coherence   = NaN(size(freq.crsspctrm));

for i = 1:size(indx,1)
  freq.coherence(i,:,:) = abs(freq.crsspctrm(i,:,:)./ ...
    sqrt(freq.powspctrm(indx(i,1),:,:).* ...
    freq.powspctrm(indx(i,2),:,:)));
end

%% visualize the standard way

siz = 0.9/(numel(freq.label) + 2);

for ch = 1:numel(freq.label)
  cfg                 = [];
  
  cfg.parameter       = 'powspctrm';
  cfg.baseline        = 'yes';
  cfg.baselinetype    = 'db';
  cfg.channel         = freq.label{ch};
  cfg.colormap        = jet;
  
  figure(ch);  clf
  
  ft_singleplotTFR(cfg, freq);
  xlabel('Time from Tone Onset (seconds)')
  ylabel('Frequency (Hz)')
  title(['Rat ' int2str(ratT.ratnums(r)) ', Tone #' ...
    int2str(t) ' of ' phases{p} ', ' ...
    freq.label{ch} ' Power'])
  print([figurefolder int2str(ratT.ratnums(r)) ...
    phases{p} int2str(t) '_Spectrogram_' ...
    freq.label{ch}],'-dpng')
  
  cfg.parameter       = 'coherence';
  cfg.baselinetype    = 'relative';
  cfg.zlim            = 'zeromax';
  
  figure(numel(freq.label) + 1)
  lft = ch/(numel(freq.label) + 2);
  
  for ref = 2:numel(freq.label)
    if ref > ch
      cfg.refchannel      = freq.label{ref};
      
      btm = (ref - 1)/(numel(freq.label) + 1);
      subplot('Position',[lft btm siz siz])
      
      ft_singleplotTFR(cfg, freq);
      colorbar('off')
      axis off
    end
  end
end

print([figurefolder int2str(ratT.ratnums(r)) ...
    phases{p} int2str(t) '_Coherograms'],'-dpng');
  
%% visualize the topography


