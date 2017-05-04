%% Normalize spectrograms & coherograms to baseline, average blocks and plot
% took 30.6 hours for power & coherence normalization of mtmfft2s spectra for
% 8.5/12 rats (no averaging blocks of tones together)

% Results still seem to have a bit of the 1/f dropoff, even though they should
% all be centered on zero with similar variance now, so this needs some
% troubleshooting.  Will do as I normalize mtmconvol data.

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype  = 'mtmconvol';  % w/ overlapping trials as moving windows
winlen    = '';           % movwin length as string, if applicable, '' if not
normtype.pow  = 'ZdB';        % pseudo-z-score of dB transformed spectrograms
% normtype.coh  = 'Zraw';     % FIXME:  none of the aggregating/averaging
%                             % scripts work for coherence!!
redonorm  = true;         % to ignore & overwrite old tone files
redoavg   = true;         % to ignore & overwrite old block files
compare   = true;         % to plot distributions before vs. after normalization
plttone   = true;         % to plot spectrograms for each tone
pltblk    = true;         % to plot spectrograms for each block of 3-4 tones
skiprats  = [];           % already processed or running on another computer

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% full loop

for r = setdiff(find(~ratT.excluded)',skiprats)
  %   try
  tic   % will time computations per rat
  
  %% loop through powspctrm & cohspctrm
  
  fields = fieldnames(normtype);
  
  for sf = 1:numel(fields)  % spectral field
    if strcmp(fields{sf},'coh')
      chnames = 'labelcmb';
      chcfg = 'channelcmb';
    else
      chnames = 'label';
      chcfg = 'channel';
    end
    
    %% define baseline freq inputfile
    
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Baseline' ...
      num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} winlen '.mat'];
    
    %% verify existence of baseline file
    
    if ~existfile_TEM(inputfile)
      errlog{r,sum(expected)} = ...
        ['Skipping rat #' num2str(ratT.ratnums(r)) '''s ' fields{sf} ...
        'spctrm because ' inputfile(numel(datafolder):end) ' was not found.'];
      warning(errlog{r,sum(expected)})
      continue % to next field
    end
    
    %% load baseline freq
    
    waitbar((r-1+(sf-1)/numel(fields))/size(ratT,1), wb, ...
      ['Loading baseline freq file: ' newline inputfile(numel(datafolder):end)])
    S = load(inputfile);
    varname = fieldnames(S);  % may be freq (for pow) or stat (for coh)
    BLfreq = S.(varname{1});  % there should only be 1
    S = [];
    
    %% loop through blocks of 3-4 tones, averaging
    
    for b = 1:numel(blknames)-1
      %% define & check for outputfile
      
      trlsinblk = blkedges(b)+1:blkedges(b+1);
      
      groupoutput = [datafolder num2str(ratT.ratnums(r)) filesep ...
        normtype.(fields{sf}) '_Norm_' spectype winlen 'TFA' fields{sf} ...
        '_' num2str(ratT.ratnums(r)) blknames{b} '_2ch.mat'];
      
      %% stop here to avoid continue
      
      if existfile_TEM(groupoutput)
        errlog{r,trlsinblk(1)} = ...
          ['Already averaged ' normtype.(fields{sf}) ' normalized data for ' ...
          blknames{b} ' of rat #' num2str(ratT.ratnums(r))];
        warning(errlog{r,trlsinblk(1)})
        if ~redoavg
          continue % to next block
        end
      end
      
      %% normalize each tone by baseline
      
      outputfiles = cell(size(trlsinblk));  % save filenames in case any are already calculated
      freq = cell(size(trlsinblk));   % but faster to avoid reloading into memory repeatedly
      
      for t = 1:numel(trlsinblk)
        %% identify phase & tone, skip if no data exists
        
        tr = trlsinblk(t);                          % trial # across all phases
        p = find(tr <= cumsum(expected),1,'first'); % phase
        tn = tr - sum(expected(1:p-1));             % tone # within phase
        
        %% stop here to avoid continue
        
        if isempty(nexfile{r,p})
          continue  % no need for a warning message when original files don't exist
        end
        
        %% define configuration params, input & output files
        
        cfg             = get_cfg_TEM(normtype.(fields{sf}), 'OrigFear');
        cfg.parameter   = [fields{sf} 'spctrm'];
        cfg.inputfile   = [datafolder num2str(ratT.ratnums(r)) filesep ...
          stimuli{1} num2str(tn) 'of' phases{p} '_' ...
          num2str(ratT.ratnums(r)) spectype 'TFA' fields{sf} winlen '.mat'];
        cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
          normtype.(fields{sf}) '_Norm_' spectype winlen 'TFA' fields{sf} '_' ...
          num2str(ratT.ratnums(r)) phases{p} '_' stimuli{1} num2str(tn) '.mat'];
        
        outputfiles{t} = cfg.outputfile;  % save filename to average w/ block
        
        %% check for in/output files
        
        if existfile_TEM(cfg.outputfile) && ~redonorm
          errlog{r,tr} = ...
            ['Already calculated ' normtype.(fields{sf}) ' normalized ' ...
            spectype winlen 'TFA ' fields{sf} 'spctrm for ' ...
            stimuli{1} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r))];
          warning(errlog{r,tr})
          continue % to next tone
        end
        
        if ~existfile_TEM(cfg.inputfile)
          errlog{r,tr} = ['Inputfile not found: ' ...
            cfg.inputfile(numel(datafolder):end)];
          warning(errlog{r,tr})
          continue  % to next tone
        end
        
        %% normalize the raw freq file by baseline (all channels)
        % if compare, plot comparison of raw vs. normalized value distributions
        
        waitbar((r-1+(sf-1+tr/sum(expected))/numel(fields))/size(ratT,1), ... % no -1 for tr because baseline is "done"
          wb, ['Normalizing ' fields{sf} 'spctrm for trial #' num2str(tr) ...
          ', rat #' num2str(ratT.ratnums(r)) ',' newline 'mean(rattime) = ' ...
          num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
        
        if compare
          fig = figure(t); clf; fig.WindowStyle = 'docked';
        end
        
        freq{t} = BLnorm_TEM(cfg,[],BLfreq,compare);
        
        %% plot spectrograms

        if plttone
          fig = figure(numel(trlsinblk)+t); clf; fig.WindowStyle = 'docked';
          [~] = plotFTmatrix_TEM([],freq{t});
        end
        
        %% reduce data in memory to 2 best channels
        
        cfg = [];
        cfg.(chcfg) = [ratT.mPFC(r) ratT.BLA(r)];   % keep in their cells!
        
        freq{t} = ft_selectdata(cfg, freq{t});
        
      end   % for trial
      
      %% pause to close figures
      
      if compare || plttone
        keyboard
      end
      
      %% verify that all tones in block were normalized (stop here to avoid continue)
      
      if ~all(cellfun(@existfile_TEM,outputfiles))
        errlog{r,tr} = ['Not all tone trials were normalized for ' ... % last tr of block
          blknames{b} '. - ' errlog{r,tr}];  % append so explanation isn't lost
        warning(errlog{r,tr})
        continue % to next block
      end
      
      %% reduce to 2 best channels, average & save the block of 3 tones
      
      waitbar((r-1+(sf-1+b/numel(blknames))/numel(fields))/size(ratT,1), ... % no -1 for b because baseline is "done"
        wb, ['Averaging normalized ' fields{sf} 'spectra for ' blknames{b} ...
        ', rat #' num2str(ratT.ratnums(r)) ',' newline 'mean(rattime) = ' ...
        num2str(round(mean(rattime,'omitnan')/60)) ' minutes']);
      
      %       %% new: using ft_freqdescriptives by way of ft_appendfreq
      %       % also don't support coherence!  come back later
      %
      %       cfg = [];
      %       cfg.parameter   = [fields{sf} 'spctrm'];
      %       cfg.appenddim   = 'rpt';
      %       cfg.tolerance   = tol;
      %       cfg.(chcfg)     = [ratT.mPFC(r) ratT.BLA(r)]; % keep in their cells!
      %
      %       if any(cellfun(@isempty, freq))
      %         cfg.inputfile = outputfiles; % cell containing tone output filenames
      %         freq = ft_appendfreq(cfg);
      %       else
      %         freq = ft_appendfreq(cfg, freq{:});  % use data in memory
      %       end
      %
      %       cfg = [];
      %       cfg.variance      = 'yes';
      %       cfg.jackknife     = 'yes';
      %
      %       freq = ft_freqdescriptives(cfg, freq);
      %
      %% old: using ft_freqgrandaverage via meanfreqomitnan
      % fine for powspctrm, but doesn't support cohspctrm
      
      cfgblock              = [];
      cfgblock.parameter    = [fields{sf} 'spctrm'];
      cfgblock.(chcfg)      = [ratT.mPFC(r) ratT.BLA(r)]; % keep in their cells!
      %       cfgblock.outputfile   = groupoutput;
      
      if any(cellfun(@isempty, freq))
        cfgblock.inputfile = outputfiles; % cell containing tone output filenames
        freq = meanfreqomitnan_TEM(cfgblock);
      else
        freq = meanfreqomitnan_TEM(cfgblock, freq{:});  % use data in memory
      end
      
      %% rename each channel to the region it represents
      
      for rrc = 1:numel(regions)
        if ~strcmp(ratT.(regions{rrc}){r},'none')
          freq.(chnames){ismember(freq.(chnames), ratT.(regions{rrc}){r})} = ...
            regions{rrc};
        end
      end
      
      %% save renamed 2ch freq file
      
      disp(['Saving freq to ' groupoutput])
      save(groupoutput,'freq');
      
      %% plot if desired
      
      if pltblk
        fig = figure(2*max(diff(blkedges))+b); clf; fig.WindowStyle = 'docked';
        [~] = plotFTmatrix_TEM([],freq);
          
        fig = figure(b); clf; fig.WindowStyle = 'docked';
        
        for ch = 1:numel(freq.(chnames))
          subplot(1,2,ch)
          imagesc(freq.time, 1:numel(freq.freq), ...
            squeeze(freq.([fields{sf} 'spctrm'])(ch,:,:)));
          
          axis xy; colorbar; colormap(jet);
          
          P = unique(nextpow2(freq.freq));
          fticks = (2.^P(1:end-1))';   % for labeling log scale frequency axes
          fticklocs = zeros(size(fticks));
          for f = 1:numel(fticks)
          [~,fticklocs(f)] = min(abs(freq.freq-fticks(f))); 	% convert to freq.freq indices
          end
          
          ax = gca;
          ax.XTick = -30:10:60;
          ax.YTick = fticklocs;
          ax.YTickLabel = {num2str(fticks)};
          clim = max(max(freq.([fields{sf} 'spctrm'])(ch,:,:),[],'omitnan'),[],'omitnan');
          ax.CLim = [-clim clim];
          xlabel('Time from Tone Onset (s)')
          ylabel('Frequency (Hz)')
          title([freq.(chnames){ch,:}])
        end
        keyboard % pause to check output
      end   % if plt
    end   % for block
  end   % for spectral field
  rattime(r) = toc;
  
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,tr} = ME;
  %       end
end   % for rat

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(sum(rattime,'omitnan')/60) ' minutes']);

