function freq = BLnorm(cfg,freq,BLfreq)
% BLnorm - performs baseline "normalization" for time-frequency data and/or
%   transforms it according to preferences specified in cfg structure as
%   follows (similar to those of FieldTrip function ft_freqbaseline):
%
%     cfg.parameter = field of freq for which to apply transformation
%       and/or baseline normalization, or cell array of strings to specify
%       multiple fields (default = 'powspctrm')
%
%   The time period to be used as baseline can be specified as:
%     cfg.baseline = [begin end] (time range within each trial, e.g.,
%           pre-stimulus period - will be passed to FieldTrip's
%           ft_freqbaseline for now),
%       'prestim' (all time before the 1st stimulus event in freq),
%       'BLfreq' (all time in optional 3rd input variable, typically output
%           of ft_freqanalysis for a separate baseline recording),
%       scalar (a single trial of freq that should be used as BLfreq), or
%       'no' (default)
%         Note:  This function omits NaNs when calculating the mean
%           baseline values, while ft_freqbaseline does not.
%
%   Different measures can be used to represent the central tendency of the
%       baseline freq data:
%     cfg.baselinecent = 'mean' (default) or 'median'
%
%   The type of baseline "normalization" can be specified as:
%     cfg.baselinetype = 'absolute' (default), 'relative', 'relchange', or
%           'vssum' (each as defined by FieldTrip), or
%       'z-score' (the output freq data is expressed relative to the
%           variance of the baseline freq data, in terms of standard
%           deviations above or below the mean within each frequency)
%         Note:  ft_freqbaseline's cfg.baselinetype = 'db' is equivalent to
%           this function's:                cfg.baselinetype = 'relative';
%                                           cfg.baselinecent = 'mean';
%                                           cfg.transtype = 'dB';
%                                           cfg.transorder = 'after';
%
%   The freq data can be optionally transformed using any of these methods:
%     cfg.transtype = 'no' (default), 'dB', 'sqrt' (experimental, since
%           units of power spectra are V^2, but it doesn't do a very good
%           job of normalizing the distribution), 'cuberoot' (TO BE ADDED -
%           or maybe change to scalar representing nthroot), or 'ln'
%           (experimental, as an arbitrary way to normalize the
%           distribution of power values over time before using mean and/or
%           std, could change to scalar log base anything)
%
%   Specify whether to perform the transformation before or after baseline
%       "normalization" (only relevant if both procedures are requested):
%     cfg.transorder = 'before' or 'after' (default) -- I think it makes
%           more sense to transform the data (to achieve a more normal
%           distribution of values) BEFORE "normalizing" it relative to
%           baseline because the mean is not a good representation of the
%           central tendency for the skewed distribution of power values
%           over time.  However, I understand that FieldTrip's
%           cfg.baselinetype = 'db'; is a standard decibel conversion of
%           the power ratio (V^2/V^2), so I'm not sure if it *ever* makes
%           sense to use dB *without* dividing one condition by another -
%           it just seems better suited to single values per frequency, as
%           with the output of ft_freqanalysis using cfg.method = 'mtmfft';
%           which lacks a time dimension.
%
%   The 2nd input variable "freq" can be loaded from a file, using:
%     cfg.inputfile     = full path string
%   The 3rd input variable "BLfreq" can be loaded from a file, using:
%     cfg.baselinefile  = full path string
%   The output variable "freq" can be saved to a file, using:
%     cfg.outputfile    = full path string
%
% written Nov. 4, 2016, by Teresa E. Madsen, Ph.D.

%% check inputs, create flags, apply defaults

if nargin < 2 || isempty(freq)
  if isfield(cfg,'inputfile') && ~isempty(cfg.inputfile)
    S = load(cfg.inputfile,'freq');
    freq = S.freq;
    S = [];
  else
    error('2nd input variable freq or cfg.inputfile is required')
  end
end

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
  cfg.parameter = 'powspctrm'; % default
end

if ~isfield(cfg,'baseline') || isempty(cfg.baseline) || ...
    (ischar(cfg.baseline) && strncmpi(cfg.baseline,'no',2))
  BL = false;   % default
else
  BL = true;  % flag indicating baseline "normalization" is requested
  if ~isfield(cfg,'baselinecent') || isempty(cfg.baselinecent)
    cfg.baselinecent = 'mean';  % default
  end
  if ~isfield(cfg,'baselinetype') || isempty(cfg.baselinetype)
    cfg.baselinetype = 'absolute';  % default
  end
  if isnumeric(cfg.baseline) && ~isscalar(cfg.baseline)
    forward = true;  % flag indicating that ft_freqbaseline will be used
    warning('Processing will be forwarded to ft_freqbaseline.')
  else
    forward = false;
    if isscalar(cfg.baseline)
      if cfg.baseline ~= 1 || ~iscell(freq.(cfg.parameter)) || ...
          cfg.baseline > numel(freq.(cfg.parameter))
        error('if cfg.baseline is scalar, it should be a trial number')
      end
    elseif strcmp(cfg.baseline,'BLfreq')
      if nargin < 3 || isempty(BLfreq)
        if isfield(cfg,'baselinefile') && ~isempty(cfg.baselinefile)
          S = load(cfg.baselinefile,'freq');
          BLfreq = S.freq;
          S = [];
        else
          error('3rd input variable BLfreq or cfg.baselinefile is required when cfg.baselinetype = ''BLfreq'';')
        end
      end
      assert(isequal(freq.dimord,BLfreq.dimord));
      assert(isequal(freq.label,BLfreq.label));
      assert(isequal(freq.freq,BLfreq.freq));
    end
  end
end

if ~isfield(cfg,'transtype') || isempty(cfg.transtype) ...
    || strncmpi(cfg.transtype,'no',2)
  trans = false; 	% default
else
  trans = true;
  if BL && (~isfield(cfg,'transorder') || isempty(cfg.transorder))
    cfg.transorder = 'after'; 	% default
  end
end

if ~BL && ~trans
  error('no normalization or transformation requested')
end

%% if different baselines are used for each trial, send to ft_freqbaseline

if forward  % BL already must be true
  if strncmpi(cfg.baselinetype, 'z', 1) || ...
      ~strncmpi(cfg.baselinecent,'mean',4)
    error('custom normalization options not yet implemented for within trial baselines')
  end
  if trans
    if strcmpi(cfg.baselinecent,'mean') && ...
        strcmpi(cfg.baselinetype,'relative') && ...
        strcmpi(cfg.transtype,'dB') && strcmpi(cfg.transorder,'after')
      % convert to ft_freqbaseline terms & remove trans fields
      cfg.baselinetype = 'db';
      cfg = rmfield(cfg,{'baselinecent','transtype','transorder'});
    else  % any transform but that
      error('data transforms not yet implemented for within trial baselines')
    end
  end
  freq = ft_freqbaseline(cfg, freq);
  warning('Output variable is freq from ft_freqbaseline.')
  return  % output of that function becomes output of this function
end

%% identify trial data of interest

dat = freq.(cfg.parameter);   % raw trial data
if ~iscell(dat)   % single trial case
  dat = {dat};
end
tdim = find(strcmpi('time',strsplit(freq.dimord,'_'))); % identify time dim

%% if normalization is desired, identify the baseline data now

if BL
  %% identify baseline freq data
  
  if isscalar(cfg.baseline)
    bld = freq.(cfg.parameter){cfg.baseline}; 	% raw baseline data
  else
    switch cfg.baseline
      case 'prestim'  % requires trial-separated freq data
        warning('''prestim'' not yet fully supported - currently restricted to 1st trial')
        bld = freq.(cfg.parameter){1}(freq.time < 0);   % raw baseline data
      case 'BLfreq'
        bld = BLfreq.(cfg.parameter); 	% raw baseline data
        if iscell(bld)
          warning('Baseline data was divided into trials - verify this concatenates them correctly')
          bld = [bld{:}];   % concatenate all trials
        end
      otherwise
        error('unsupported cfg.baseline')
    end
  end
  
  %% if transform is desired before normalization, transform both now
  
  if trans && strncmpi(cfg.transorder,'b',1)
    %% transform data
    
    switch cfg.transtype
      case 'dB'
        for tr = 1:numel(dat)   % one trial at a time
          dat{tr} = 10.*log10(dat);   % transformed trial data
        end
        bld = 10.*log10(bld);   % transformed baseline data
      case 'sqrt'
        for tr = 1:numel(dat)
          dat{tr} = sqrt(dat{tr});
        end
        bld = sqrt(bld);
      case 'ln'
        for tr = 1:numel(dat)
          dat{tr} = log(dat{tr});
        end
        bld = log(bld);
      otherwise
        error('unsupported cfg.transtype')
    end
  end
  
  %% identify central tendencies of baseline data
  
  switch cfg.baselinecent
    case 'mean'
      cbld = mean(bld,tdim,'omitnan');
    case 'median'
      cbld = median(bld,tdim,'omitnan');
    otherwise
      error('unsupported measure for identifying the central tendency of the baseline data')
  end
  
  %% normalize each trial relative to central tendencies of baseline
  
  for tr = 1:numel(dat)
    %% replicate central tendencies of baseline over duration of this trial
    
    rcbld = repmat(cbld,1,1,size(dat{tr},tdim));
    
    %% normalize freq data
    
    switch cfg.baselinetype
      case 'absolute'
        dat{tr} = dat{tr} - rcbld;
      case 'relative'
        dat{tr} = dat{tr} ./ rcbld;
      case 'relchange'
        dat{tr} = (dat{tr} - rcbld) ./ rcbld;
      case {'normchange','vssum'}
        dat{tr} = (dat{tr} - rcbld) ./ (dat{tr} + rcbld);
      case 'z-score'
        dat{tr} = (dat{tr} - rcbld) ./ std(bld,[],tdim,'omitnan');
      otherwise
        error('unsupported cfg.baselinetype');
    end
  end
end

%% if transform is desired after or without normalization, do it now

if trans
  if ~BL || (BL && strncmpi(cfg.transorder,'a',1))
    %% transform trial data
    
    for tr = 1:numel(dat)
      switch cfg.transtype
        case 'dB'
          dat{tr} = 10.*log10(dat{tr});   % transformed trial data
        case 'sqrt'
          dat{tr} = sqrt(dat{tr});
        case 'ln'
          dat{tr} = log(dat{tr});
        otherwise
          error('unsupported cfg.transtype')
      end
    end
  end
end

%% reconstruct output

freq.(cfg.parameter) = dat;
freq.previous.cfg = freq.cfg;
freq.cfg = cfg;

%% save output, if desired

if isfield(cfg,'outputfile') && ~isempty(cfg.outputfile)
  disp(['Saving normalized data to ' cfg.outputfile])
  save(cfg.outputfile,'freq')
end

end
