%% Completely automated artifact rejection!
% process each channel independently, removing clipping, large, and jump
% artifacts based on an automated threshold, so no human intervention is
% required!

info_diff4fear                   % load all background info (filenames, etc)

chcolor = lines(32);  % max # of channels

%% full loop

for r = 7   % 1:size(ratT,1)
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
  
  %   [~,tr] = ismember([8 1 1; 2 1 3],data.trialinfo,'rows');
  %   fig = figure(next); clf; fig.WindowStyle = 'docked'; hold all;
  %   next = next + 1;
  %   h = probplot('half normal', ...
  %     abs([data.trial{tr(1)}(:); data.trial{tr(2)}(:)]));
  %   h(1).Color = chcolor(1,:);
  %   ax = gca;  ax.XGrid = 'on';  ax.YGrid = 'on';
  
  %% perform artifact detection on each channel separately
  for ch = 1:numel(data.label)
    %% divide data into channels
    
    cfg           = [];
    cfg.channel   = ch;
    
    data1ch = ft_selectdata(cfg,data);
    
    %% replace large artifacts w/ NaNs
    
    %     mu = 0;   sigma = 1;  pd = makedist('Normal',mu,sigma);
    %     y = [(1e-6) 1-(1e-6)];  % 1 in a million on the low and high ends
    %     x = icdf(pd,y) = [-4.7534    4.7534] so just use a z-score of 5
    thresh = 5*std([data1ch.trial{:}]);
    for tr = 1:numel(data.trial)
      data.trial{tr}(ch, abs(data1ch.trial{tr}) > thresh) = NaN;
    end
    
    %% take 1st derivative of signal
    
    cfg = [];
    cfg.absdiff = 'yes';
    
    d1dat = ft_preprocessing(cfg,data1ch);
    
    %% replace jump artifacts with NaNs
    
    thresh = 5*std([d1dat.trial{:}]);
    for tr = 1:numel(data.trial)
      data.trial{tr}(ch,abs(d1dat.trial{tr}) > thresh) = NaN;
    end
    
    %% take 2nd derivative of signal
    
    cfg = [];
    cfg.absdiff = 'yes';
    
    d2dat = ft_preprocessing(cfg,d1dat);
    
    %% replace clipping artifacts with NaNs (needs verification)
    
    clipVthresh = 5;
    for tr = 1:numel(data.trial)
      ident = abs(d1dat.trial{tr}) <= clipVthresh;
      % determine the number of consecutively identical samples
      dur = zeros(size(ident));
      up = find(diff([0 ident])== 1);
      dw = find(diff([ident 0])==-1);
      for k=1:length(up)
        dur(up(k):dw(k)) = dw(k)-up(k);
      end
      data.trial{tr}(ch, dur > 50) = NaN;
    end
    
    %% detect NaNs as artifacts, adding padding
    
    
    
    %% preview data
    
    cfg = [];
    cfg.channel = ch;
    
    cfg = ft_databrowser(cfg,data);
    
    %% reject artifacts & save single channel data file
    
    
    
  end
  
  %% remerge each channel file into one cleaned data file
  
end