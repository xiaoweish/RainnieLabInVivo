function freq = BLnorm_TEM(cfg,freq,BLfreq)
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
%           ft_freqbaseline for now and be fully implemented later),
%       'BLfreq' (all time in optional 3rd input variable, typically output
%           of ft_freqanalysis for a separate baseline recording), or
%       'no' (default)
%
%     cfg.tol = scalar in same units as frequency (e.g., Hz), max allowable 
%           difference between baseline & freq frequency bins, defaults to
%           half the smallest distance between frequencies within either
%           scale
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
%           this function's:                cfg.baselinecent = 'mean';
%                                           cfg.baselinetype = 'relative';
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

%% check basic inputs, apply defaults

if nargin < 2 || isempty(freq)
  if isfield(cfg,'inputfile') && ~isempty(cfg.inputfile)
    S = load(cfg.inputfile,'freq');
    freq = S.freq;
    S = []; %#ok<NASGU> clearing memory
  else
    error('2nd input variable freq or cfg.inputfile is required')
  end
end

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
  cfg.parameter = 'powspctrm'; % default
end

dimord = strsplit(freq.dimord,'_');
assert(isequal(numel(dimord),ndims(freq.(cfg.parameter))));
timedim = find(strcmpi('time',dimord));   % identify time dim
dat = freq.(cfg.parameter);               % raw trial data

%% check baseline related inputs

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
    if strcmp(cfg.baseline,'BLfreq')
      if ~isfield(cfg,'tol') || isempty(cfg.tol)
        cfg.tol = min(min(diff([freq.freq; BLfreq.freq],1,2)))/2; % default value
      end
      
      if nargin < 3 || isempty(BLfreq)
        if isfield(cfg,'baselinefile') && ~isempty(cfg.baselinefile)
          S = load(cfg.baselinefile,'freq');
          BLfreq = S.freq;
          S = []; %#ok<NASGU> clearing memory
        else
          error('3rd input variable BLfreq or cfg.baselinefile is required when cfg.baselinetype = ''BLfreq'';')
        end
      end
      
      assert(isequal(freq.label,BLfreq.label));
      assert(isfield(BLfreq,cfg.parameter));
      assert(max(diff([freq.freq; BLfreq.freq],1,1)) < cfg.tol)
              
      BLdimord = strsplit(BLfreq.dimord,'_');
      assert(isequal(numel(BLdimord),ndims(BLfreq.(cfg.parameter))));
      
      switch numel(dimord) - numel(BLdimord)
        case 0
          assert(isequal(dimord,BLdimord));
          trldim = find(strcmpi('rpt',dimord));       % identify trial dim
          if ~isempty(trldim)
            assert(isequal(1,size(BLfreq.(cfg.parameter),trldim)));
          end   % there should only be one trial in BLfreq
          bld = BLfreq.(cfg.parameter); 	% raw baseline data
        case 1  % data may have trials while baseline may not
          trldim = strcmpi('rpt',dimord);             % identify trial dim
          assert(isequal(dimord(~trldim),BLdimord));  % others should match
          trldim = find(trldim);
          
          % add a singleton dimension 1, shifting others right
          bld = shiftdim(BLfreq.(cfg.parameter),-1);
          if trldim ~= 1  % if that's not the right place, fix it
            dims = 1 + (1:numel(BLdimord));   % new positions of each dim
            bld = permute(bld, [dims(1:trldim-1) 1 dims(trldim:end)]);
          end   % bld should now have the same dimord as freq
        otherwise
          error('freq and BLfreq should have the same dimord or differ only by trials')
      end
    end
  end
end

%% check transform related inputs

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

%% perform baseline "normalization" if desired

if BL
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
  
  %% identify central tendencies of baseline data
  
  switch cfg.baselinecent
    case 'mean'
      cbld = mean(bld,timedim,'omitnan');
    case 'median'
      cbld = median(bld,timedim,'omitnan');
    otherwise
      error('unsupported measure for identifying the central tendency of the baseline data')
  end
  
  %% normalize each trial relative to central tendencies of baseline
  
  r = ones(1,numel(dimord));
  if ~isempty(trldim)
    r(trldim) = size(dat,trldim);
  end
  r(timedim) = size(dat,timedim);
  
  rcbld = repmat(cbld,r); % replicate mean baseline over trials & time
  
  %% normalize freq data
  
  switch cfg.baselinetype
    case 'absolute'
      dat = dat - rcbld;
    case 'relative'
      dat = dat ./ rcbld;
    case 'relchange'
      dat = (dat - rcbld) ./ rcbld;
    case {'normchange','vssum'}
      dat = (dat - rcbld) ./ (dat + rcbld);
    case 'z-score'
      dat = (dat - rcbld) ./ std(bld,[],timedim,'omitnan');
    otherwise
      error('unsupported cfg.baselinetype');
  end
end

%% if transform is desired after or without normalization, do it now

if trans
  if ~BL || (BL && strncmpi(cfg.transorder,'a',1))
    %% transform trial data
    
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
