%% extract features from spectrograms & coherograms for stats, correlation
% with behavior, and/or tracking over time

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

zthresh       = 15;         % analyze data cleaned using this artifact threshold
cthresh       = 3;          % and this clipping threshold
spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
winlen        = 3;          % movwin(1) = length of moving windows
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.coh  = 'Zraw';     % pseudo-z-score of coherograms (no transform)
redo          = false;      % to ignore & overwrite old files
plt           = true;       % to plot visualization of extracted features

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat
fields = fieldnames(normtype);

%% loop through all rats

for r = setdiff(find(~ratT.excluded)',skiprats)
  tic   % will time computations per rat
  %% preallocate aggregate variable

  stat = struct('dimord','rpt_chan_time', 'peakf',[], 'peakpow',[], 'peakprom',[]);

  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for sf = 1:numel(fields)  % spectral field
    if strcmp(fields{sf},'coh')
      chnames = 'labelcmb';
    else
      chnames = 'label';
    end
    
    %% define baseline freq inputfile
    
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Baseline' ...
      num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} num2str(winlen) 's.mat'];
    
    %% verify existence
    
    if ~exist(inputfile,'file')
      warning(['Skipping rat #' num2str(ratT.ratnums(r)) '''s ' fields{sf} ...
        'spctrm because ' inputfile(numel(datafolder):end) ' was not found.'])
      continue % to next field
    end
    
    %% load baseline freq
    
    waitbar((r-1)/size(ratT,1), wb, ['Loading baseline freq file: ' ...
      newline inputfile(numel(datafolder):end)])
    S = load(inputfile);
    varname = fieldnames(S);  % may be freq (for pow) or stat (for coh)
    BLfreq = S.(varname{1});  % there should only be 1
    S = [];
    
    %% identify & quantify time-frequency ridges in baseline data
    
    
    
    %% process 1 trial at a time to minimize memory use
    
    s = 1;  % there are only CS+s in this experiment
    
    for p = 1:3    % phase number, excluding baseline
      for tn = 1:expected(p)   % trial number within phase
        tr = sum([tn expected(1:p-1)]); % trl # over whole expt. for errlog
        
        %% or spectro/coherograms

freqinputfile = [datafolder num2str(ratT.ratnums(r)) filesep stimuli{s} ...
  num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) spectype 'TFA' ...
  fields{sf} num2str(mtmf.movwin(1)) 's.mat'];

load(freqinputfile)

goodchs{r} = freq.label;
ch = ismember(freq.label,ratT.mPFC{r});
tfm = squeeze(freq.([fields{sf} 'spctrm'])(ch,:,:));
foi = freq.freq;
toi = freq.time;
w = freq.cfg.tapsmofrq;

% clearvars freq

%% experiment w/ ridge extraction to identify delta frequency & strength
% have to start with unnormalized (& untransformed) spectrogram (expects energy)

% single ridge with no penalty for switching frequencies is simple & works fine
% for this strong delta signal

% tfmsc = tfm.*repmat(foi',1,size(tfm,2));  % scale by 1/f
mx = max(abs(tfm(:)))*ones(size(toi));
% nr = 3;
% nfb = find(foi >= 6,1,'first') - find(foi <= 4,1,'last');
% nfb = find(foi == max(fridge(:,1)));
fridge = tfridge(tfm,foi); %,0.01,'NumRidges',nr,'NumFrequencyBins',nfb);
% 1st ranges 1.8-10.1 Hz before tone, drifts from 3.5 to 2.8 Hz during tone,
% ranges 2.3-5 Hz after tone
mf = find(foi > (max(fridge(:)) + w),1,'first');
figure; imagesc(toi,foi(1:(mf+1)), 10*log10(tfm(1:(mf+1),:)));
colormap(jet); colorbar; axis xy; 
hold all; 
% for n = 1:nr
plot(toi,fridge,'w');   % (:,n)
plot(toi,fridge - 2*w,'--w');
plot(toi,fridge + 2*w,'--w');
% end

%% quantify ridge prominence

rpow = NaN(size(toi));
for t = 1:numel(toi)
  rpow(t) = sum(tfm(foi >= (fridge(t) - 2*w) & foi <= (fridge(t) + 2*w), t), ...
    1, 'includenan');
end
rprom = rpow./sum(tfm,1,'includenan');
figure; plot(toi,rpow); hold all; 
yyaxis right; plot(toi,rprom);

%% correlate freq & tuning

figure; scatter(fridge(toi <= 0), rprom(toi <= 0)); hold all; 
scatter(fridge(toi > 0 & toi <= 30), rprom(toi > 0 & toi <= 30))
scatter(fridge(toi > 30), rprom(toi > 30))
legend({'Before','During','After'})

%% explore similar FT functions to identify a reasonable data structure

% maybe something like
stat = struct('peakf',fridge', 'peakpow',rpow, 'peakprom',rprom, 'time',toi);
% but with dimord subj_rpt_chan_time? do any functions use both subj & rpt?
% I guess I could just add rat # as a column in trialinfo

% FT_FREQDESCRIPTIVES computes descriptive univariate statistics of the
% frequency or time-frequency decomposition of the EEG/MEG signal, thus the
% power spectrum and its standard error - only across trials or subjects (1st
% dim, which is removed from output). 

% FT_FREQSTATISTICS computes significance probabilities and/or critical values
% of a parametric statistical test or a non-parametric permutation test - across
% trials, subjects, or separate inputs, grouped according to a custom design
% matrix.

% http://www.fieldtriptoolbox.org/faq/how_can_i_test_for_correlations_between_neuronal_data_and_quantitative_stimulus_and_behavioural_variables?s[]=design
