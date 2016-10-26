%% Completely automated artifact rejection!
% process each channel independently, removing clipping, large, and jump
% artifacts based on an automated threshold, so no human intervention is
% required!

info_diff4fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'RawLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % Clean LFP data with individual channel artifacts replaced with NaNs,
  % remerged to include all channels
  outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllCleanLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
  next = 1;   % overwrite figures from previous rat
  
  %% check for output file
  if exist(outputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' ...
      outputfile ' already exists.'])
    continue
  end
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' ...
      inputfile ' was not found. Run FT_preproc_Diff4Fear_TEM.m first.'])
    continue
  end
  
  %% load input data
  
  disp(['Loading ' inputfile])
  load(inputfile)
  
  if numel(data.trial) ~= 55
    warning(['Rat #' num2str(ratT.ratnums(r)) ' has ' ...
      num2str(numel(data.trial)) ' original trials.'])
  end
  
  %% perform artifact detection on each channel separately
  for ch = [15 19]  % 1:numel(data.label)
    %% divide data into channels
    
    cfg           = [];
    cfg.channel   = ch;
    
    data1ch = ft_selectdata(cfg,data);
    
    %     next = 1;   % overwrite figures from previous channel
    %% replace large artifacts w/ NaNs
    
    fig = figure(next); clf; fig.WindowStyle = 'docked'; hold all;
    next = next + 1; clearvars h
    for tr = find(data1ch.trialinfo(:,1) > 1)'  % skip context & 1st trials
      h{tr} = histogram(abs(data1ch.trial{tr}));
      h{tr}.Normalization = 'probability';
%       h{tr}.BinWidth = 25;
    end
    xlabel('Amplitude (uV)');
    thresh = input(['Where does the data deviate from normality? ' ...
      'X > ']);
    data1ch.trial{tr}(abs(data1ch.trial{tr}) > thresh) = NaN;
    data.trial{tr}(ch,abs(data1ch.trial{tr}) > thresh) = NaN;
    
      %% take 1st derivative of signal
      
      cfg = [];
      cfg.absdiff = 'yes';
      
      d1dat = ft_preprocessing(cfg,data1ch);
      
      %% replace jump artifacts with NaNs
      
      
      
      %% take 2nd derivative of signal
      
      cfg = [];
      cfg.absdiff = 'yes';
      
      d2dat = ft_preprocessing(cfg,d1dat);
      
      %% replace clipping artifacts with NaNs
      
      
      
      %% save single channel data file
      
      
      
    end
    
    %% remerge each channel file into one cleaned data file
    
  end