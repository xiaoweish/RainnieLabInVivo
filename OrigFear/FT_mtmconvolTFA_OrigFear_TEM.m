%% Calculate raw spectrograms & coherograms using mtmconvol

CleanSlate  % provides a clean slate to start working with new data/scripts

h = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here
gen = get_cfg_TEM('gen', 'OrigFear');  % collect general parameters of interest
mtmc = get_cfg_TEM('mtmconvol', 'OrigFear');  % and parameters for analysis

zthresh   = 15;     % use data cleaned with this artifact threshold
cthresh   = 3;      % and this clipping threshold
redo      = false;  % to ignore & overwrite old files
skiprats  = [];     % already processed or running on another computer

errlog = cell(size(ratT,1), sum(expected));   % preallocate for error messages
rattime = NaN(size(ratT,1), 1);   % preallocate for computation time per rat

%% full loop

for r = setdiff(find(~ratT.excluded)',skiprats)
  %   try
  tic   % will time computations per rat
  %% define inputfile
  
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' num2str(zthresh) '_clip' num2str(cthresh) ...
    '_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
  
  %% check for input data
  
  if ~existfile_TEM(inputfile)
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ...
      ' because ' inputfile ' was not found.'])
    continue  % to next rat
  end
  
  %% load input data (all chans, tone trials, artifacts replaced w/ nans)
  
  waitbar((r-1)/size(ratT,1), h, ...
    ['Loading allch data for rat #' num2str(ratT.ratnums(r)) ...
    ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
  S = load(inputfile,'data');
  data = S.data;
  S = [];   % use empty set instead of clearvars inside parfor loop
  
  %% define baseline outputfile
  
  outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmconvolTFA_new.mat'];
  
  %% check if it exists
  %%% previous output seems valid but doesn't match currently preferred foi in
  %%% get_cfg_TEM - still need to verify tone trial data
  
  if existfile_TEM(outputfile) && ~redo
    errlog{r,sum(expected)} = ['mtmconvolTFA already calculated for Rat #' ...
      num2str(ratT.ratnums(r)) '''s Baseline. Skipping.'];
    warning(errlog{r,sum(expected)})
  else  % not continue, as that would skip all tone trials for this rat
    waitbar((r-0.9)/size(ratT,1), h, ...
      ['Preparing baseline data for rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
    %% separate baseline & break into sub-trials no longer than mtmc.pad
    
    cfg = [];
    cfg.trials    = data.trialinfo(:,2) == 0;  % wherever there's no stimulus
    cfg.length    = mtmc.pad;
    cfg.overlap   = 0;
    
    tmpdat = ft_redefinetrial(cfg, data);
    
    %% mark & remove artifacts from baseline data
    
    [artifact,tmpdat,times] = artifact_nan2zero_TEM(tmpdat);
    
    cfg = [];
    % naming this artifact "allnan" will leave a permanent record in the
    % data.cfg.previous structure to remind me that non-uniform NaNs were
    % replaced w/ 0s
    cfg.artfctdef.allnan.artifact 	= artifact;
    cfg.artfctdef.reject            = 'partial';
    cfg.artfctdef.minaccepttim      = min(mtmc.t_ftimwin);
    
    tmpdat = ft_rejectartifact(cfg,tmpdat);
    
    %% calculate baseline freqanalysis
    
    waitbar((r-0.8)/size(ratT,1), h, ...
      ['Calculating baseline freq for rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
    cfg = mtmc;   % parameters defined in info_origfear
    cfg.toi = 0:min(mtmc.t_ftimwin)/2:min(90*15,tmpdat.time{end}(end));
    cfg.keeptrials  = 'no';
    
    freq = ft_freqanalysis(cfg, tmpdat);
    
    %% check for errors
    
    assert(numel(cfg.foi) == numel(freq.freq))
    assert(numel(cfg.toi) == numel(freq.time))
    assert(all(ismembertol(freq.freq, cfg.foi, tol, 'DataScale', 1)))
    assert(all(ismembertol(freq.time, cfg.toi, tol, 'DataScale', 1)))
    
    %% re-replace artifacts w/ NaNs in power & coherence & save freq
    
    for ch = 1:numel(freq.label)
      badt = [times{ch,:}];
      if ~isempty(badt)
        ci = find(any(strcmp(freq.label{ch}, freq.labelcmb)));
        %       fig = figure(ch); clf; fig.WindowStyle = 'docked';
        %       imagesc(10*log10(squeeze(freq.powspctrm(ch,:,:)))); axis xy;
        %       fig = figure(50+ch); clf; fig.WindowStyle = 'docked';
        %       m = floor(sqrt(numel(ci))); n = ceil(numel(ci)/m);
        %       for c = 1:numel(ci)
        %         subplot(m,n,c);
        %         imagesc(10*log10(abs(squeeze(freq.crsspctrm(ci(c),:,:)))));
        %         axis xy
        %       end
        for t = 1:numel(freq.time)
          for f = 1:numel(freq.freq)
            mint = freq.time(t) - freq.cfg.t_ftimwin(f);
            maxt = freq.time(t) + freq.cfg.t_ftimwin(f);
            if any(badt > mint & badt < maxt)
              freq.powspctrm(ch,f,t) = NaN;
              freq.crsspctrm(ci,f,t) = NaN;
            end
          end
        end
        %       fig = figure(100+ch); clf; fig.WindowStyle = 'docked';
        %       imagesc(10*log10(squeeze(freq.powspctrm(ch,:,:)))); axis xy
        %       fig = figure(150+ch); clf; fig.WindowStyle = 'docked';
        %       for c = 1:numel(ci)
        %         subplot(m,n,c);
        %         imagesc(10*log10(abs(squeeze(freq.crsspctrm(ci(c),:,:)))));
        %         axis xy
        %       end
        %       keyboard; % inspect & close figures
      end
    end
    waitbar((r-0.6)/size(ratT,1), h, ['Saving baseline freq for rat #' ...
      num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
      num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
    save(outputfile, 'freq', '-v7.3');
  end
  
  waitbar((r-0.5)/size(ratT,1), h, ...
    ['Preparing tone trials for rat #' num2str(ratT.ratnums(r)) ...
    ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
  %% trim tone-trials to core mtmc.pad time
  
  cfg = [];
  cfg.trials  = data.trialinfo(:,2) == 1;   % wherever there's a CS+
  cfg.toilim  = [median(mtmc.toi)-mtmc.pad/2+1/fsample ...
    median(mtmc.toi)+mtmc.pad/2-1/fsample];   % cut 2 samples to avoid rounding errors
  
  tmpdat = ft_redefinetrial(cfg, data);
  
  %% mark & remove artifacts
  
  [artifact,tmpdat,times] = artifact_nan2zero(tmpdat);
  
  cfg = [];
  % naming this artifact "allnan" will leave a permanent record in the
  % data.cfg.previous structure to remind me that non-uniform NaNs were
  % replaced w/ 0s
  cfg.artfctdef.allnan.artifact 	= artifact;
  cfg.artfctdef.reject            = 'partial';
  cfg.artfctdef.minaccepttim      = min(mtmc.t_ftimwin);
  
  tmpdat = ft_rejectartifact(cfg,tmpdat);
  
  %% loop through all tone trials
  
  trlinfo = unique(tmpdat.trialinfo,'rows','stable');
  for tr = 1:size(trlinfo,1)  % trial # across all phases
    %% define trial outputfile
    
    tn = trlinfo(tr,1);   % trial number within phase
    s = trlinfo(tr,2);    % stimulus type (1 for CS+ or 0 for none)
    p = trlinfo(tr,3);    % phase number
    
    outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
      stimuli{s} num2str(tn) 'of' phases{p} '_' ...
      num2str(ratT.ratnums(r)) 'mtmconvolTFA_new.mat'];
    
    %% check for outputfile
    
    if existfile_TEM(outputfile) && ~redo
      errlog{r,tr} = ['mtmconvolTFA already calculated for ' ...
        stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
        num2str(ratT.ratnums(r)) '. Skipping.'];
      warning(errlog{r,tr})
      continue  % to next trial
    end
    
    waitbar((r-0.4+0.4*((tr-1)/size(trlinfo,1)))/size(ratT,1), h, ...
      ['Calculating freq for tone trial #' tr ', rat #' ...
      num2str(ratT.ratnums(r)) ', mean(rattime) = ' ...
      num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
    %% calculate trial spectrogram
    
    cfg         = mtmc;  % see info_origfear
    cfg.trials  = ismember(tmpdat.trialinfo, trlinfo(tr,:), 'rows');
    
    freq = ft_freqanalysis(cfg,tmpdat);
    
    %% check for errors
    
    assert(numel(cfg.foi) == numel(freq.freq))
    assert(numel(cfg.toi) == numel(freq.time))
    assert(all(ismembertol(freq.freq, cfg.foi, tol, 'DataScale', 1)))
    assert(all(ismembertol(freq.time, cfg.toi, tol, 'DataScale', 1)))
    
    %% re-replace artifacts w/ NaNs in power & csd and save freq
    
    for ch = 1:numel(freq.label)
      badt = [times{tr,ch}];
      if ~isempty(badt) && any(...
          badt > (min(freq.time) - max(freq.cfg.t_ftimwin)) & ...
          badt < (max(freq.time) + max(freq.cfg.t_ftimwin)))
        ci = find(any(strcmp(freq.label{ch}, freq.labelcmb)));
        %         fig = figure(ch); clf; fig.WindowStyle = 'docked';
        %         imagesc(10*log10(squeeze(freq.powspctrm(ch,:,:)))); axis xy;
        %         fig = figure(50+ch); clf; fig.WindowStyle = 'docked';
        %         m = floor(sqrt(numel(ci))); n = ceil(numel(ci)/m);
        %         for c = 1:numel(ci)
        %           subplot(m,n,c);
        %           imagesc(10*log10(abs(squeeze(freq.crsspctrm(ci(c),:,:)))));
        %           axis xy
        %         end
        for t = 1:numel(freq.time)
          for f = 1:numel(freq.freq)
            mint = freq.time(t) - freq.cfg.t_ftimwin(f);
            maxt = freq.time(t) + freq.cfg.t_ftimwin(f);
            if any(badt > mint & badt < maxt)
              freq.powspctrm(ch,f,t) = NaN;
              freq.crsspctrm(ci,f,t) = NaN;
            end
          end
        end
        %         fig = figure(100+ch); clf; fig.WindowStyle = 'docked';
        %         imagesc(10*log10(squeeze(freq.powspctrm(ch,:,:)))); axis xy
        %         fig = figure(150+ch); clf; fig.WindowStyle = 'docked';
        %         for c = 1:numel(ci)
        %           subplot(m,n,c);
        %           imagesc(10*log10(abs(squeeze(freq.crsspctrm(ci(c),:,:)))));
        %           axis xy
        %         end
        %         keyboard % inspect figures
        %         close all
      end
    end
    waitbar((r-0.4+0.4*((tr-0.5)/size(trlinfo,1)))/size(ratT,1), h, ...
      ['Saving freq for tone trial #' tr ', rat #' num2str(ratT.ratnums(r)) ...
      ', mean(rattime) = ' num2str(mean(rattime,'omitnan')/60) ' minutes']);
  
    save(outputfile, 'freq', '-v7.3');
  end
  rattime(r) = toc;
  %   catch ME
  %     warning(ME.message);
  %     errlog{r,sum(expected)+1} = ME;
  %   end
end

waitbar(1, h, ['Done!  Total time: ' ...
  num2str(sum(rattime,'omitnan')/60) ' minutes']);