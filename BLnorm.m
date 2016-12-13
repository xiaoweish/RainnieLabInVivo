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
%       'Trial1Pre' (average over all time before the 1st stimulus event in
%           freq),
%       'BLfreq' (average over all time in optional 3rd input variable,
%           typically output of ft_freqanalysis for a separate baseline
%           recording), or
%       'no' (default)
%         Note:  This function omits NaNs when calculating the mean
%           baseline values, while ft_freqbaseline does not.
%
%   The type of baseline "normalization" can be specified as:
%     cfg.baselinetype = 'absolute' (default), 'relative', 'relchange', or
%           'vssum' (each as defined by FieldTrip), or 
%       'z-score' (the output freq data is expressed relative to the
%           variance of the baseline freq data, in terms of standard
%           deviations above or below the mean within each frequency)
%         Note:  ft_freqbaseline's cfg.baselinetype = 'db' is equivalent to
%           this function's:                cfg.baselinetype = 'relative';
%                                           cfg.transtype = 'dB';
%                                           cfg.transorder = 'after';
%
%   The freq data can be optionally transformed using any of these methods:
%     cfg.transtype = 'no' (default), 'dB', 'sqrt' (experimental, since
%           units of power spectra are V^2, but it doesn't do a very good
%           job of normalizing the distribution), or 'ln' (experimental, as
%           an arbitrary way to normalize the distribution of power values
%           over time before using mean and/or std)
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
%   The output can be saved to a file using:
%     cfg.outputfile = full path string
%
% written Nov. 4, 2016, by Teresa E. Madsen, Ph.D.

%% check inputs, create flags

if nargin < 2 && (~isfield(cfg,'inputfile') || isempty(cfg.inputfile))
  error('freq input variable is required')
end

if nargin < 3 && isfield(cfg,'baselinetype') && ...
    ~isempty(cfg.baselinetype) && strncmpi(cfg.baselinetype,'BL',2)
  error('3rd input variable is required when cfg.baselinetype = ''BLfreq'';')
end

if ~isfield(cfg,'baseline') || isempty(cfg.baseline) || ...
    (ischar(cfg.baseline) && strncmpi(cfg.baseline,'no',2))
  BL = false;   % default
else
  BL = true;
  if ~isfield(cfg,'baselinetype') || isempty(cfg.baselinetype)
    cfg.baselinetype = 'absolute';  % default
  end
  if isnumeric(cfg.baseline)
    forward = true;
    warning('Processing will be forwarded to ft_freqbaseline.')
  else
    forward = false;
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

if forward
  if strncmpi(cfg.baselinetype, 'z', 1)  % BL already must be true
    error('z-score normalization not yet implemented for within trial baselines')
  end
  if trans 	% BL already must be true
    if strcmpi(cfg.baselinetype,'relative') && ...
        strcmpi(cfg.transtype,'dB') && strcmpi(cfg.transorder,'after')
      % convert to ft_freqbaseline terms & remove trans fields
      cfg.baselinetype = 'db';
      cfg = rmfield(cfg,{'transtype','transorder'});
    else
      error('data transforms not yet implemented for within trial baselines')
    end
  end
  freq = ft_freqbaseline(cfg, freq);
  warning('Output variable is freq from ft_freqbaseline.')
  return  % output of that function becomes output of this function
end

%% identify trial data of interest

dat = freq.(cfg.parameter);   % raw trial data

%% if normalization is desired, identify the baseline data now

if BL
  %% identify baseline freq data
  
  switch cfg.baseline
    case 'Trial1Pre'  % requires trial-separated freq data
      warning('''Trial1Pre'' not yet fully supported - current only uses freq data from 1st trial with time < 0.')
      bld = freq.(cfg.parameter){1}(freq.time < 0);     % raw baseline data
    case 'BLfreq'
      bld = BLfreq.(cfg.parameter); 	% raw baseline data
    otherwise
      error('unsupported cfg.baseline')
  end
  
  %% if transform is desired before normalization, transform both now
  
  if trans && strncmpi(cfg.transorder,'b',1)
    %% transform data
    
    switch cfg.transtype
      case 'dB'
        dat = 10.*log10(dat);   % transformed trial data
        bld = 10.*log10(bld);   % transformed baseline data
      case 'sqrt'
        dat = sqrt(dat);
        bld = sqrt(bld);
      case 'ln'
        dat = log(dat);
        bld = log(bld);
      otherwise
        error('unsupported cfg.transtype')
    end
  end
  
  %% average & replicate baseline data
  
  mbld = repmat(mean(bld,3,'omitnan'),1,1,size(dat,3));
  
  %% normalize freq data
  
  switch cfg.baselinetype
    case 'absolute'
      dat = dat - mbld;
    case 'relative'
      dat = dat ./ mbld;
    case 'relchange'
      dat = (dat - mbld) ./ mbld;
    case {'normchange','vssum'}
      dat = (dat - mbld) ./ (dat + mbld);
    case 'z-score'
      dat = (dat - mbld) ./ std(bld,[],3,'omitnan');
    otherwise
      error('unsupported cfg.baselinetype');
  end
end

%% if transform is desired after or without normalization, do it now

if trans
  if ~BL || (BL && strncmpi(cfg.transorder,'a',1))
    %% transform data
    
    switch cfg.transtype
      case 'dB'
        dat = 10.*log10(dat);   % transformed trial data
      case 'sqrt'
        dat = sqrt(dat);
      case 'ln'
        dat = log(dat);
      otherwise
        error('unsupported cfg.transtype')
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
