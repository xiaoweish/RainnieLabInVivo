%% Normalize spectrograms & coherograms to baseline, plot if desired

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype = 'mtmfft';
normtype.pow = 'z_dB';     % pseudo-z-score of dB transformed spectrograms
normtype.csd = 'z-score';  % pseudo-z-score of coherograms (no transform)
redo = false;             % to ignore & overwrite old files

errlog = cell(size(ratT,1), sum(expected));   % MEs saved w/in cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %   try
  tic   % will time computations per rat
  
  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for s = 1:numel(fields)
  %% define baseline freq inputfile
  
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA' fields{s} '.mat'];
  
  %% verify existence
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' ' fields{s} ...
      'spctrm because ' inputfile ' was not found.'])
    continue % to next rat
  end
  
  %% load baseline freq
  
  waitbar((r-1)/size(ratT,1), wb, ...
    ['Loading baseline freq file: ' inputfile(numel(datafolder):end)])
  S = load(inputfile);
  varname = fieldnames(S);   % may be freq (for pow) or stat (for coh)
  BLfreq = S.(varname{1});
  S = [];
  
  %% process 1 trial at a time to minimize memory use
  
  s = 1;  % there are only CS+s in this experiment
  
  for p = 1:3    % phase number, excluding baseline
    for tn = 1:expected(p)   % trial number within phase
    %% define trial outputfile
    
    outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
      stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
      'mtmfftTFA' normtype 'Norm' fields{s} '.mat'];
    
    %% check for outputfile
    
    if exist(outputfile,'file') && ~redo
      errlog{r,tr} = ['mtmfftTFA already calculated for ' ...
        stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
        num2str(ratT.ratnums(r)) '. Skipping.'];
      warning(errlog{r,tr})
      continue  % to next trial
    end
    
    waitbar((r-0.4+0.4*((tr-1)/numel(data.trial)))/size(ratT,1), wb, ...
      ['Calculating freq for tone trial #' num2str(tr) ', rat #' ...
      num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
      num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
    
    %% restructure into moving windows as trials
    
    cfg = [];
    cfg.trials  = tr;
    cfg.length  = movwin(1);
    cfg.overlap = (movwin(1)-movwin(2))/movwin(1);
    
    tmpdat = ft_redefinetrial(cfg, data);
    
    %% calculate spectra
    
    cfg = mtmf;
    freq = ft_freqanalysis(cfg, tmpdat);
    
    % verified that this error check is unnecessary:  mtmfft selectively
    % marks channel/trial pairs as NaNs when they contain any NaNs without
    % affecting other channels & trials, which also means it's unnecessary
    % to remove those artifacts
%     if any(isnan(freq.powspctrm(:))) || any(isnan(freq.crsspctrm(:)))
%       twnan = false(size(freq.powspctrm,1), size(freq.labelcmb,1));
%       for twin = 1:size(freq.powspctrm,1)
%         for chp = 1:size(freq.labelcmb,1)
%           twnan(twin,chp) = all(isnan(freq.crsspctrm(twin,chp,:)));
%         end
%         for ch = 1:numel(freq.label)
%           twnan(twin,ch) = all(isnan(freq.powspctrm(twin,ch,:))) || ...
%             twnan(twin,ch);   % or this was already marked as true for csd
%         end
%       end
%       if any(twnan(:)) && ... % all channels either are or aren't NaNs together
%           (all(all(twnan(:,1:numel(freq.label)),2) | all(~twnan(:,1:numel(freq.label)),2)) || ...   % for power
%           all(all(twnan(:,(numel(freq.label)+1):end),2) | all(~twnan(:,(numel(freq.label)+1):end),2)))  % for csd
%         error(['freq.powspctrm and/or freq.crsspctrm is all NaNs across all channels for ' ...
%           num2str(sum(all(twnan,2))) ' of ' num2str(size(twnan,1)) ' time windows.']);
%       end
%     end
    
    %% convert trial spectra to timebins of a spectrogram
    
    freq.time = cellfun(@median, tmpdat.time);
    dimtok_old = strsplit(freq.dimord, '_');
    dimtok_old = strrep(dimtok_old, 'rpt', 'time');
    freq.dimord = 'chan_freq_time';   % standard for output of other TFAs
    dimtok_new = strsplit(freq.dimord, '_');
    dimord = zeros(size(dimtok_new));
    for dim = 1:numel(dimtok_new)
      dimord(dim) = find(strcmp(dimtok_new{dim},dimtok_old));
    end
    freq.powspctrm = permute(freq.powspctrm, dimord);
    freq.crsspctrm = permute(freq.crsspctrm, dimord);
    freq.trialinfo = unique(freq.trialinfo, 'rows');
    
    %% save spectrogram
    
    waitbar((r-0.4+0.4*((tr-0.5)/numel(data.trial)))/size(ratT,1), wb, ...
      ['Saving freq for tone trial #' num2str(tr) ', rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
  
    save(outputfile, 'freq', '-v7.3');
    
  end
  rattime(r) = toc;
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,tr} = ME;
  %       end
end

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(sum(rattime,'omitnan')/60) ' minutes']);