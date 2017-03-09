%% Calculate raw spectrograms & coherograms using mtmfft in moving windows

CleanSlate  % provides a clean slate to start working with new data/scripts

h = waitbar(0,'Initializing...');   % will display progress through loop

% load all background info & final analysis parameters
info_origfear %#ok<*SAGROW> multiple variables preallocated here  

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = false;   % to ignore & overwrite old files

errlog = cell(size(ratT,1), sum(expected));   % MEs saved w/in cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %   try
  tic   % will time computations per rat
  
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
  
  waitbar((r-1)/size(ratT,1), h, ['Loading allch data for rat #' ...
    num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
    num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
  
  load(inputfile);
  
  %% define baseline outputfiles
  
  outputold = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
  outputpow = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFApow.mat'];
  outputcoh = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmfftTFAcoh.mat'];
  
  %% check if it exists
  
  if exist(outputpow,'file') && exist(outputcoh,'file') && ~redo
    errlog{r,sum(expected)} = ['mtmfftTFA already calculated and converted for Rat #' ...
      num2str(ratT.ratnums(r)) '''s Baseline. Skipping.'];
    warning(errlog{r,sum(expected)})
    goodchs{r} = allchs;
  else
    if exist(outputold,'file')
      errlog{r,sum(expected)} = ['mtmfftTFA already calculated, but not converted, for Rat #' ...
        num2str(ratT.ratnums(r)) '''s Baseline.'];
      warning(errlog{r,sum(expected)})
      load(outputold)
      goodchs{r} = freq.label; 
    else
      waitbar((r-0.9)/size(ratT,1), h, ...
        ['Preparing baseline data for rat #' num2str(ratT.ratnums(r)) ...
        ', mean(rattime) = ' num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
      
      %% restructure into moving windows as trials
      
      cfg = [];
      cfg.trials  = data.trialinfo(:,2) == 0;  % wherever there's no stimulus
      cfg.length  = movwin(1);
      cfg.overlap = (movwin(1)-movwin(2))/movwin(1);
      
      tmpdat = ft_redefinetrial(cfg, data);
      
      %% for baseline only, reject trials with any artifacts, keep 1st 1000
      
      goodchtrls = cell2mat(cellfun(@(x) all(~isnan(x),2), ...
        tmpdat.trial, 'UniformOutput', false));
      ngoodchspertrl = sort(sum(goodchtrls,1),'descend');
      ngoodchs = ngoodchspertrl(1000);  % >= 1000 trials have >= this many good channels
      
      if ngoodchs < 2   % coherence calculation won't work
        error('fewer than 2 good channels found in baseline data')
      end
      
      [~, chnum] = sort(sum(goodchtrls,2),'descend');
      goodchs{r} = tmpdat.label(sort(chnum(1:ngoodchs))); % best chans sorted back into numerical order
      goodtrls = find(all(goodchtrls(cfg.channels,:),1),1000,'first');
      
      if numel(goodtrls) < 1000
        error('problem finding 1000 artifact-free windows in baseline data')
      end
      
      cfg = [];
      
      cfg.channel = goodchs{r};
      cfg.trials = goodtrls;
      
      tmpdat = ft_selectdata(cfg, tmpdat);
      
      %% calculate baseline separately
      
      cfg = mtmf;
      freq = ft_freqanalysis(cfg, tmpdat);
      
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
    end
    
    %% convert crsspctrm to cohspctrm & save
    
    cfg = [];
    cfg.method      = 'coh';
    cfg.complex     = 'complex';
    cfg.channel     = goodchs{r};
    cfg.outputfile  = outputcoh;
    
    stat = ft_connectivityanalysis(cfg,freq);
    
    %% remove crsspctrm & save powspctrm
    
    freq = rmfield(freq,{'crsspctrm','labelcmb'});
    
    waitbar((r-0.6)/size(ratT,1), h, ['Saving baseline freq for rat #' ...
      num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
      num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
    
    save(outputpow, 'freq', '-v7.3');
  end
  
  waitbar((r-0.5)/size(ratT,1), h, ...
    ['Preparing tone trials for rat #' num2str(ratT.ratnums(r)) ...
    ', mean(rattime) = ' num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
  
  %% trim tone-trials to core 90s + 1 window length
  
  cfg = [];
  cfg.trials = data.trialinfo(:,2) == 1;   % wherever there's a CS+
  cfg.toilim = [smtoi(1) - movwin(1)/2, smtoi(end) + movwin(1)/2];
  
  data = ft_redefinetrial(cfg, data);
  
  %% process 1 trial at a time to minimize memory use
  
  for tr = 1:numel(data.trial)
    %% define trial outputfile
    
    tn = data.trialinfo(tr,1);   % trial number within phase
    s = data.trialinfo(tr,2);    % stimulus type (1 for CS+ or 0 for none)
    p = data.trialinfo(tr,3);    % phase number
    
    outputold = [datafolder num2str(ratT.ratnums(r)) filesep ...
      stimuli{s} num2str(tn) 'of' phases{p} '_' ...
      num2str(ratT.ratnums(r)) 'mtmfftTFA.mat'];
    outputpow = [datafolder num2str(ratT.ratnums(r)) filesep ...
      stimuli{s} num2str(tn) 'of' phases{p} '_' ...
      num2str(ratT.ratnums(r)) 'mtmfftTFApow.mat'];
    outputcoh = [datafolder num2str(ratT.ratnums(r)) filesep ...
      stimuli{s} num2str(tn) 'of' phases{p} '_' ...
      num2str(ratT.ratnums(r)) 'mtmfftTFAcoh.mat'];
    
    %% check for outputfiles
    
    if exist(outputpow,'file') && exist(outputcoh,'file') && ~redo
      errlog{r,tr} = ['mtmfftTFA already calculated and converted for ' ...
        stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
        num2str(ratT.ratnums(r)) '. Skipping.'];
      warning(errlog{r,tr})
      continue  % to next trial
    end
    
    if exist(outputold,'file')
      errlog{r,sum(expected)} = ['mtmfftTFA already calculated, but not converted, for ' ...
        stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
        num2str(ratT.ratnums(r)) '.'];
      warning(errlog{r,sum(expected)})
      load(outputold)
      goodchs{r} = intersect(goodchs{r}, freq.label); % reduce to what is best across all trials
    else
      waitbar((r-0.4+0.4*((tr-1)/numel(data.trial)))/size(ratT,1), h, ...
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
    cfg.channel   = goodchs{r};
    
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
    end
    
    goodchs{r} = intersect(goodchs{r}, freq.label); % reduce to what is best across all trials
    
    %% convert crsspctrm to cohspctrm & save
    
    cfg = [];
    cfg.method      = 'coh';
    cfg.complex     = 'complex';
    cfg.channel     = goodchs{r};
    cfg.outputfile  = outputcoh;
    
    stat = ft_connectivityanalysis(cfg,freq);
    
    %% remove crsspctrm & save powspctrm
    
    freq = rmfield(freq,{'crsspctrm','labelcmb'});
    
    waitbar((r-0.4+0.4*((tr-0.5)/numel(data.trial)))/size(ratT,1), h, ...
      ['Saving freq for tone trial #' num2str(tr) ', rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
    
    save(outputpow, 'freq', '-v7.3');
    
  end
  rattime(r) = toc;
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,tr} = ME;
  %       end
end

waitbar(1, h, ['Done!  Total time: ' ...
  num2str(sum(rattime,'omitnan')/60) ' minutes']);

%% save goodchs & errlog

save([datafolder 'goodchs' datestr(now,29) ...
  '_FT_mtmfftTFA_OrigFear_TEM'],'goodchs')

save([datafolder 'errlog' datestr(now,29) ...
  '_FT_mtmfftTFA_OrigFear_TEM'],'errlog')
