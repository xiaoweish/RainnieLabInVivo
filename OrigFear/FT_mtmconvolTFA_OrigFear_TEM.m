%% Calculate raw spectrograms & coherograms using mtmfft in moving windows

CleanSlate  % provides a clean slate to start working with new data/scripts

info_origfear   % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = true;   % to ignore & overwrite old files

errlog = cell(size(ratT,1),numel(allchs));   % MEs saved w/in tr# cells

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %% define outputfile
  
  outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllTones' num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
  
  %% check if it exists
  
  if exist(outputfile,'file') && ~redo
    errlog{r} = ['mtmconvolTFA already calculated for Rat #' ...
      num2str(ratT.ratnums(r)) '. Skipping.'];
    warning(errlog{r})
    continue  % to next rat
  end
  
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
  
  %% separate baseline & break into sub-trials no longer than mtmc.pad
  
  cfg = [];
  cfg.trials    = data.trialinfo(:,2) == 0;  % wherever there's no stimulus
  cfg.length    = mtmc.pad;
  cfg.overlap   = 0;
  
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
  
  %% calculate baseline separately
  
  cfg = mtmc;   % parameters defined in info_origfear
  cfg.toi         = 0:min(mtmc.t_ftimwin)/2:3600;
  cfg.keeptrials  = 'no';
  
  freq = ft_freqanalysis(cfg, tmpdat);
  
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
  
  disp(['Saving baseline freq for rat #' num2str(ratT.ratnums(r))])
  save([datafolder num2str(ratT.ratnums(r)) filesep 'Baseline' ...
    num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'], 'freq', '-v7.3');
  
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
  
  %% calculate all tone trials together
  % try this first - if memory causes problems, switch back to looping
  % through trials as in wavTFAbyChTrl
  
  cfg = mtmc;   % parameters defined in info_origfear
  cfg.keeptrials  = 'yes';
  
  tmpfreq = ft_freqanalysis(cfg, tmpdat);
  
  %% merge sub-trials back into tone-trials
  
  trlinfo = unique(tmpfreq.trialinfo,'rows','stable');
  freq = struct([]);
  for df = fieldnames(tmpfreq)'
    dims = size(tmpfreq.(df{1}));
    if ~any(dims == size(tmpfreq.trialinfo,1))  % this assumes the # of trials is not the same as the # of foi, toi, channels, etc.
      freq.(df{1}) = tmpfreq.(df{1});
    elseif dims(1) == size(tmpfreq.trialinfo,1) ...
        && ~(dims(2:end) == size(tmpfreq.trialinfo,1))  % ensures specificity
      freq.(df{1}) = nan([size(trlinfo,1),dims(2:end)]);
      for tr = 1:size(trlinfo,1)  % trial # across all phases
        st = ismember(tmpfreq.trialinfo, trlinfo(tr,:), 'rows');
        freq.(df{1})(tr,:,:,:) = mean(tmpfreq.(df{1})(st,:,:,:),1,'omitnan');
      end
    else
      error('add alternatives to dim(1) & only dim(1) == # of trials')
    end
  end
  
  %% re-replace artifacts w/ NaNs in power & coherence & save freq
  
  for tr = 1:size(freq.trialinfo,1)
    for ch = 1:numel(freq.label)
      badt = [times{ch,tr}];
      if ~isempty(badt)
        ci = find(any(strcmp(freq.label{ch}, freq.labelcmb)));
        fig = figure(ch); clf; fig.WindowStyle = 'docked';
        imagesc(10*log10(squeeze(freq.powspctrm(tr,ch,:,:)))); axis xy;
        fig = figure(50+ch); clf; fig.WindowStyle = 'docked';
        m = floor(sqrt(numel(ci))); n = ceil(numel(ci)/m);
        for c = 1:numel(ci)
          subplot(m,n,c);
          imagesc(10*log10(abs(squeeze(freq.crsspctrm(tr,ci(c),:,:)))));
          axis xy
        end
        for t = 1:numel(freq.time)
          for f = 1:numel(freq.freq)
            mint = freq.time(t) - freq.cfg.t_ftimwin(f);
            maxt = freq.time(t) + freq.cfg.t_ftimwin(f);
            if any(badt > mint & badt < maxt)
              freq.powspctrm(tr,ch,f,t) = NaN;
              freq.crsspctrm(tr,ci,f,t) = NaN;
            end
          end
        end
        fig = figure(100+ch); clf; fig.WindowStyle = 'docked';
        imagesc(10*log10(squeeze(freq.powspctrm(tr,ch,:,:)))); axis xy
        fig = figure(150+ch); clf; fig.WindowStyle = 'docked';
        for c = 1:numel(ci)
          subplot(m,n,c);
          imagesc(10*log10(abs(squeeze(freq.crsspctrm(tr,ci(c),:,:)))));
          axis xy
        end
        keyboard % inspect & close figures
      end
    end
  end
  
  disp(['Saving trial freq for rat #' num2str(ratT.ratnums(r))])
  save(outputfile,'freq','-v7.3');
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,ch}{tr} = ME;
  %       end
end