%% Merges spectrograms across channels and trials (excluding baseline)

CleanSlate  % provides a clean slate to start working with new data/scripts
% by clearing all variables, figures, and the command window

info_origfear            % load all background info & final parameters

errlog = cell(size(ratT,1), numel(allchs)); 	% MEs saved w/in nested cells
% rat x channel, then phase x tone #

%% which spectrograms to merge

zthresh   = 15;     % which artifact threshold to use the data from
cthresh   = 3;      % and which clipping threshold
spectype  = 'wav';  % wavelet TFA
normtype  = 'z_dB'; % z-score based on mu & sigma of dB-transformed baseline spectrograms
redo      = false;  % to ignore pre-existing outputs and overwrite them
plt       = false;  % to plot & pause execution to check each step

%% full loop

for r = find(~ratT.excluded)'
  %% define outputfile
  
  ratfolder = [datafolder num2str(ratT.ratnums(r)) filesep];
  outputfile = [ratfolder normtype 'Norm_' spectype 'TFA_' ...
    num2str(ratT.ratnums(r)) 'merged.mat'];
  
  %% check if it exists
  
  if exist(outputfile,'file') && ~redo
    errlog{r,numel(allchs)+1}.warning = ['Skipping rat #' num2str(ratT.ratnums(r)) ...
      ' because outputfile ' outputfile(numel(ratfolder)+1:end) ...
      ' already exists.'];
    warning(errlog{r,numel(allchs)+1}.warning)
    continue  % to next rat
  end
  
  %% initialize list of trial filenames
  
  trfiles2merge = cell(sum(expected(1:3)),1);
  nexttr = 1; 	% next cell to fill
  
  %% loop through all phases of fear conditioning & extinction
  
  for p = 1:3   % 1:numel(phases) w/o baseline
    %% loop through tones
    
    for tn = 1:expected(p)
      %% define trial outputfile
      
      troutputfile = [ratfolder normtype 'Norm_' spectype 'TFA_' ...
        stimuli{1} num2str(tn) 'of' phases{p} '_' ...
        num2str(ratT.ratnums(r)) 'allchs.mat'];
      
      %% check if it exists
      
      if exist(troutputfile,'file') && ~redo
        trfiles2merge{nexttr} = troutputfile;   % still needs to be merged with other trials
        nexttr = nexttr + 1;
        errlog{r,numel(allchs)+1}.warning = ['Skipping ' stimuli{1} ' ' ...
          num2str(tn) ' of ' phases{p} ' for rat #' ...
          num2str(ratT.ratnums(r)) ' because outputfile ' ...
          troutputfile(numel(ratfolder)+1:end) ' already exists.'];
        warning(errlog{r,numel(allchs)+1}.warning)
        continue  % to next channel
      end
      
      %% initialize list of channel filenames
      
      chfiles2merge = cell(numel(allchs),1);
      nextch = 1; 	% next cell to fill
      
      %% loop through channels
      % this needs to be innermost so bad channels will be skipped, rather than
      % any trials containing a bad channel
      
      for ch = 1:numel(allchs)
        %% name input file
        
        inputfile = [ratfolder normtype 'Norm' ...
          stimuli{1} num2str(tn) 'of' phases{p} '_' ...
          num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
        
        %% check if it exists
        
        if ~exist(inputfile,'file')
          errlog{r,ch}{p,tn}.warning = ['Skipping ' stimuli{1} ' ' ...
            num2str(tn) ' of ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch} ...
            ' because inputfile ' inputfile(numel(ratfolder)+1:end) ...
            ' not found.'];
          warning(errlog{r,ch}{p,tn}.warning)
          continue % to next tone
        end
        
        %% add filename to list
        
        chfiles2merge{nextch} = inputfile;
        nextch = nextch + 1;
        
      end   % channels
      
      %% check whether any files were found
      
      if all(cellfun(@isempty, chfiles2merge))
        errlog{r,numel(allchs)+1}{p,tn}.warning = ['Skipping ' ...
          stimuli{1} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
          num2str(ratT.ratnums(r)) ' because no matching spectrograms were found.'];
        warning(errlog{r,numel(allchs)+1}{p,tn}.warning)
        continue % to next channel
      end
      
      %% (try to) merge all channels for this trial
      
      cfg = [];
      cfg.parameter   = 'powspctrm';
      cfg.appenddim   = 'chan';
      cfg.tolerance   = 0.0005;   % applies to both freq (Hz) & time (s)
      cfg.inputfile   = chfiles2merge;
      cfg.outputfile  = troutputfile;
      
      try
        ft_appendfreq(cfg);
        
        trfiles2merge{nextch} = troutputfile;   % add filename to list
        nexttr = nexttr + 1;
      catch ME
        errlog{r,numel(allchs)+1}{p,tn}.error = ME;
        warning(errlog{r,numel(allchs)+1}{p,tn}.error.message)
        
        keyboard  % re-run ft_appendfreq(cfg) to debug and ID bad chs
        
        badch = input('Which channels (by cell #) should be excluded?');
        
        chfiles2merge(badch) = [];
        cfg.inputfile   = chfiles2merge;
        
        try
          ft_appendfreq(cfg);
          
          trfiles2merge{nextch} = troutputfile;   % add filename to list
          nexttr = nexttr + 1;
        catch ME  % this time we'll leave it alone
          errlog{r,numel(allchs)+1}{p,tn}.error = ME;
          warning(errlog{r,numel(allchs)+1}{p,tn}.error.message)
        end
      end % try
    end % tone
  end % phase
  
  %% check whether any files were found
  
  if all(cellfun(@isempty, trfiles2merge))
    errlog{r,numel(allchs)+1}.warning = ['Skipping rat #' ...
      num2str(ratT.ratnums(r)) ' because no matching spectrograms were found.'];
    warning(errlog{r,numel(allchs)+1}.warning)
    continue % to next rat
  end
  
  %% (try to) merge all trials for this rat
  
  cfg = [];
  cfg.parameter   = 'powspctrm';
  cfg.appenddim   = 'rpt';    % trials (repeats?)
  cfg.tolerance   = 0.0005;   % applies to both freq (Hz) & time (s)
  cfg.inputfile   = trfiles2merge;
  cfg.outputfile  = outputfile;
  
  try
    ft_appendfreq(cfg);
  catch ME
    errlog{r,numel(allchs)+1}.error = ME;
    warning(errlog{r,numel(allchs)+1}.error.message)
    
    keyboard  % re-run ft_appendfreq(cfg) to debug and ID bad chs
  end % try
end % rat

%% save errlog

disp('Analysis complete!  Saving errlog.')
save([datafolder 'errlog' datestr(now,29) ...
  '_FT_mergeTFA_OrigFear_TEM'], 'errlog')
