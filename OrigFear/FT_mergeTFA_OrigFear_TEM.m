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
normtype = 'z_dB';  % z-score based on mu & sigma of dB-transformed baseline spectrograms
redo      = false;  % to ignore pre-existing outputs and overwrite them
plt       = false;  % to plot & pause execution to check each step

%% full loop

for r = find(~ratT.excluded)'
  %   try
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
  
  %% initialize list of channel filenames
  
  chfiles2merge = cell(numel(allchs),1);
  nextch = 1; 	% next cell to fill
  
  %% loop through channels
  
  for ch = 1:numel(allchs)
    %       try
    %% define outputfile
    
    choutputfile = [ratfolder normtype 'Norm_' spectype 'TFA_' ...
      num2str(ratT.ratnums(r)) allchs{ch} 'alltrial.mat'];
    
    %% check if it exists
    
    if exist(choutputfile,'file') && ~redo
      chfiles2merge{nextch} = choutputfile;   % still needs to be merged with other channels
      nextch = nextch + 1;
      errlog{r,ch}.warning = ['Skipping ' allchs{ch} ' of rat #' ...
        num2str(ratT.ratnums(r)) ' because outputfile ' ...
        choutputfile(numel(ratfolder)+1:end) ' already exists.'];
      warning(errlog{r,ch}.warning)
      continue  % to next channel
    end
    
    %% initialize list of trial filenames
    
    trfiles2merge = cell(sum(expected(1:3)),1);
    nexttr = 1; 	% next cell to fill
    
    %% loop through all phases of fear conditioning & extinction
    
    for p = 1:3 % 1:numel(phases) w/o baseline
      %           try
      
      %% loop through tones, adding each filename to list
      
      for tn = 1:expected(p)
        %               try
        %% name input file
        
        inputfile = [ratfolder normtype 'Norm' ...
          stimuli{s} num2str(tn) 'of' phases{p} '_' ...
          num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
        
        %% check if it exists
        
        if ~exist(inputfile,'file')
          errlog{r,ch}{p,tn}.warning = ['Skipping ' stimuli{s} ' ' ...
            num2str(tn) ' of ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch} ...
            ' because inputfile ' inputfile(numel(ratfolder)+1:end) ...
            ' not found.'];
          warning(errlog{r,ch}{p,tn}.warning)
          continue % to next tone
        end
        
        %% add filename to list
        
        trfiles2merge{nexttr} = inputfile;
        nexttr = nexttr + 1;
        
        %               catch ME
        %                 errlog{r,ch}{p,tn}.error = ME;
        %                 warning(errlog{r,ch}{p,tn}.error.message)
        %               end
      end % tone
      %           catch ME
      %             errlog{r,ch}{p,max(expected)+1}.error = ME;
      %             warning(errlog{r,ch}{p,max(expected)+1}.error.message)
      %           end
    end % phase
    
    %% check whether any files were found
    
    if all(cellfun(@isempty, trfiles2merge))
      errlog{r,ch}.warning = ['Skipping ' allchs{ch} ' for rat #' ...
        num2str(ratT.ratnums(r)) ' because no matching spectrograms were found.'];
      warning(errlog{r,ch}.warning)
      continue % to next channel
    end
    
    %% merge all trials for this channel
    
    cfg = [];
    cft.parameter   = 'powspctrm';
    cfg.tolerance   = 0.01;
    cfg.inputfile   = trfiles2merge;
    cfg.outputfile  = choutputfile;
    
    ft_appendfreq(cfg);
    
    %% add filename to list
    
    chfiles2merge{nextch} = choutputfile;
    nextch = nextch + 1;
    
    %       catch ME
    %         errlog{r,ch}.error = ME;
    %         warning(errlog{r,ch}.error.message)
    %       end % try
  end % channels
  
  %% check whether any files were found
  
  if all(cellfun(@isempty, chfiles2merge))
    errlog{r,numel(allchs)+1}.warning = ['Skipping rat #' num2str(ratT.ratnums(r)) ...
      ' because no matching spectrograms were found.'];
    warning(errlog{r,numel(allchs)+1}.warning)
    continue % to next rat
  end
  
  %% merge all channels for this rat
  
  cfg = [];
  cft.parameter   = 'powspctrm';
  cfg.tolerance   = 0.01;
  cfg.inputfile   = chfiles2merge;
  cfg.outputfile  = outputfile;
  
  ft_appendfreq(cfg);
  
  %   catch ME
  %     errlog{r,numel(allchs)+1}.error = ME;
  %     warning(errlog{r,numel(allchs)+1}.error.message)
  %   end % try
end % rat

%% save errlog

disp('Analysis complete!  Saving errlog.')
save([datafolder 'errlog' datestr(now,29) ...
  '_FT_mergeTFA_OrigFear_TEM'], 'errlog')
