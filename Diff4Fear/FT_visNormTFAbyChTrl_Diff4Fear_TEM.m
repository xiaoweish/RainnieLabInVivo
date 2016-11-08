%% Plots & saves normalized spectrograms for each channel & trial

CleanSlate  % provides a clean slate to start working with new data/scripts
% by clearing all variables, figures, and the command window

info_diff4fear            % load all background info & final parameters
errlog = cell(size(ratT,1),numel(allchs)); 	% MEs saved w/in structure and/or tr# cells

%% to normalize data using custom BLnorm function before plotting

cfg = [];
cfg.parameter = 'powspctrm';
cfg.baseline = 'BLfreq';

normtype = 'standard';  % based on FieldTrip's cfg.baselinetype = 'dB';
% decibel transform of power ratio
cfg.baselinetype = 'relative';
cfg.transtype = 'dB';
cfg.transorder = 'after';

% normtype = 'experimental';  % what I think makes the most sense
% cfg.baselinetype = 'z-score';
% cfg.transtype = 'ln';
% cfg.transorder = 'before';

%% to plot only specific file(s)

zthresh = 15;       % which artifact threshold to use the data from
spectype = 'faster';

%% full loop

for r = 1:size(ratT,1)
  %% find available spectrogram files
  
  foldername = [datafolder num2str(ratT.ratnums(r))];
  filelist = what(foldername);
  
  %% preallocate variables
  
  pndx = cell(numel(filelist.mat),numel(phases));
  chndx = cell(numel(filelist.mat),numel(allchs));
  sndx = cell(numel(filelist.mat),numel(stimuli));
  
  %% find indices of relevant info in all filenames
  
  for p = 1:numel(phases)
    pndx(:,p) = strfind(filelist.mat,phases{p});
  end
  for ch = 1:numel(allchs)
    chndx(:,ch) = strfind(filelist.mat,allchs{ch});
  end
  for s = 1:numel(stimuli)
    sndx(:,s) = strfind(filelist.mat,stimuli{s});
  end
  tndx = strfind(filelist.mat,'of');
  zndx = strfind(filelist.mat,['_z' num2str(zthresh) '_']); % only finds desired files
  stndx = strfind(filelist.mat,spectype); % only finds desired files
  
  %% put file info in a more legible format
  
  fileS = cell2struct([filelist.mat, pndx, chndx, sndx, tndx, zndx, stndx], ...
    [{'filename'}; phases(:); allchs; {'CSplus'; 'CSminus'; 'tndx'; 'zndx'; 'stndx'}], 2);
  
  %% loop through channels
  
  for ch = 1:numel(allchs)
    %% identify baseline file
    
    filenums = find(~arrayfun(@(x) isempty(x.(allchs{ch})),fileS) & ...
      ~arrayfun(@(x) isempty(x.Baseline),fileS) & ...
      ~arrayfun(@(x) isempty(x.zndx),fileS) & ...
      ~arrayfun(@(x) isempty(x.stndx),fileS));
    
    %% stop here to avoid continue
    
    if numel(filenums) < 1
      errlog{r,ch}.baseline = ['No baseline freq file found for rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}];
      warning(errlog{r,ch}.baseline)
      continue
    elseif numel(filenums) > 1
      errlog{r,ch}.baseline = ['More than one baseline freq file found for rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}];
      warning(errlog{r,ch}.baseline)
      keyboard  % select one? narrow criteria?
    else
      %% load baseline freq file
      
      baselinefile = [foldername filesep fileS(filenums).filename];
      disp(['Loading baseline freq data for rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}])
      S = load(baselinefile,'freq');
      freqBL = S.freq;
      S = [];
    end
    
    %% loop through all phases & both stimulus types
    
    for p = 1:numel(phases)
      for s = 1:numel(stimuli)
        if s == 1
          st = 'CSplus';
        elseif s == 2
          st = 'CSminus';
        end
        
        filenums = find(~arrayfun(@(x) isempty(x.(allchs{ch})),fileS) & ...
          ~arrayfun(@(x) isempty(x.(phases{p})),fileS) & ...
          ~arrayfun(@(x) isempty(x.(st)),fileS) & ...
          ~arrayfun(@(x) isempty(x.zndx),fileS) & ...
          ~arrayfun(@(x) isempty(x.stndx),fileS));
        
        %% stop here to avoid continue
        
        if numel(filenums) < 9   % spectrograms don't exist for all 9 tones
          errlog{r,ch}.(phases{p}.(st)) = ['Fewer than 9 ' ...
            stimuli{s} ' freq files found during ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch}];
          warning(errlog{r,ch}.(phases{p}).(st))
          continue
        end
        
        %% loop through all freq files, IDing tone # -- PROBLEM HERE -- THIS COMES UP WITH NANS
        
        tonenum = NaN(size(filenums));
        for k = 1:numel(filenums)
          tonenum(k) = str2double(fileS(filenums(k)).filename(numel(stimuli{s})+1:...
            fileS(filenums(k)).tndx));
        end
        
        %% check for duplicates or >9
        
        if numel(tonenum) > numel(unique(tonenum))
          errlog{r,ch}.(phases{p}.(st)) = ['Duplicate ' ...
            stimuli{s} ' tone #s found during ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch}];
          warning(errlog{r,ch}.(phases{p}).(st))
          keyboard  % select one? narrow criteria?
        end
        
        if max(tonenum) > 9
          errlog{r,ch}.(phases{p}.(st)) = [stimuli{s} ...
            ' tone #s >9 found during ' phases{p} ' for rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch}];
          warning(errlog{r,ch}.(phases{p}).(st))
          keyboard  % select one? narrow criteria?
        end
        
        %% loop through blocks of 3 tones, averaging
        
        for b = 1:3
          %% check for averaged/normalized freq file
          
          groupoutput = [foldername filesep normtype 'NormBlock' ...
            num2str(b) stimuli{s} 'of' phases{p} '_' ...
            num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
          
          %% stop here to avoid continue
          
          if exist(groupoutput,'file')
            errlog{r,ch}.(phases{p}.(st)).block{b} = ['Already averaged ' ...
              normtype ' normalized data for ' stimuli{s} ' block ' ...
              num2str(b) ' of ' phases{p} ' for rat #' ...
              num2str(ratT.ratnums(r)) ', ' allchs{ch}];
            warning(errlog{r,ch}.(phases{p}).(st).block{b})
            continue
          end
          
          %% loop through 3 tones per block, normalizing
          
          for t = 1:3
            %% check for normalized freq file
            
            tn = t + 3*(b-1);
            
            outputfile = [foldername filesep normtype 'Norm' ...
              stimuli{s} num2str(tn) 'of' phases{p} '_' ...
              num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
            
            %% stop here to avoid continue
            
            if exist(outputfile,'file')
              errlog{r,ch}.(phases{p}.(st)).block{b}.tone{tn} = ...
                ['Already calculated ' normtype ' normalized data for ' ...
                stimuli{s} ' ' num2str(tn) ' of ' phases{p} ' for rat #' ...
                num2str(ratT.ratnums(r)) ', ' allchs{ch}];
              warning(errlog{r,ch}.(phases{p}).(st).block{b}.tone{tn})
              continue
            end
            
            %% load the raw freq file
            
            rawfile = [foldername filesep fileS(filenums(tonenum(k))).filename];
      disp(['Loading baseline freq data for rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}])
      S = load(baselinefile,'freq');
      freqBL = S.freq;
      S = [];
            
            %% verify sufficiently similar foi to baseline
            
            
            
            %% check for all NaNs for any frequency before, during, or after tone
            
            
            
            %% normalize the raw freq file by baseline
            
            
            
          end
          %% verify that all 3 tones were normalized
          
          
          
          %% average the block of 3 tones
          
          
          
          %% check for errors
          
          
          
        end
      end
    end
  end
end