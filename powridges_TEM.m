function [ stat ] = powridges_TEM( cfg,freq )
% POWRIDGES_TEM uses the Matlab function tfridge to identify the strongest
%   oscillation in each channel's raw power spectrum, even if it drifts across
%   frequencies over time (no penalty for changing frequencies works fine for
%   power, but not for coherence).
%
% INPUTS:
%   cfg   = struct of configuration parameters, optional, may contain fields:
%     inputfile, outputfile, channel, trials
%   freq  = struct of ft_datatype_freq, with required fields:
%     dimord, trialinfo, label, time, freq
%     powspctrm   = must be raw (unnormalized)
%     freq.cfg must contain historical data on the generating call to
%       ft_freqanalysis, as it will be searched for tapsmofrq to define the
%       bandwidth (w)
%
% OUTPUT:
%   stat  = struct of ft_dataype_timelock, with fields:
%     label, time, trialinfo from freq input
%     dimord  = 'rpt_chan_time' for all following
%     fridge  = peak frequency (Hz) by timebin
%     rpow    = sum of raw power within +/-w of the ridge frequency by timebin
%     rprom   = rpow ./ total raw spectral power per timebin
%     rtun    = rpow ./ sum of raw power in same size bands above & below ridge

%% load input variable, if necessary

if nargin < 2 || isempty(freq)
  load(cfg.inputfile)
end

%% check config

w = ft_findcfg(freq.cfg,'tapsmofrq');   % finds field w/in nested previous cfgs
% FIXME:  expand this to work with other methods of ft_freqanalysis

dimord = strsplit(freq.dimord,'_');
dimsiz = size(freq.powspctrm);

if ~any(strcmpi(dimord,'chan'))
  assert(numel(freq.label) == 1 && (isempty(cfg) || ~isfield(cfg,'channel') ...
    || isempty(cfg.channel) || ischar(cfg.channel) || ...   % char can be 'all' or the name of one channel
    (iscell(cfg.channel) && numel(cfg.channel) == 1) || cfg.channel == 1), ...
    'multiple channels are named, but not specified in dimord')
  cfg.channel = 1;
  dimord = [{'chan'} dimord];
  freq.powspctrm = shiftdim(freq.powspctrm,-1);   % adds singleton dimension
  dimsiz = size(freq.powspctrm);
end

if ~any(strcmpi(dimord,'rpt'))
  cfg.trials = 1;
  dimord = [{'rpt'} dimord];
  freq.powspctrm = shiftdim(freq.powspctrm,-1);   % adds singleton dimension
  dimsiz = size(freq.powspctrm);
end

assert(strcmpi(strjoin(dimord,'_'),'rpt_chan_freq_time'),'dimord is not as expected')

if isempty(cfg) || ~isfield(cfg,'channel') || isempty(cfg.channel) ...
    || strcmpi(cfg.channel,'all')
  cfg.channel = 1:numel(freq.label);
elseif iscell(cfg.channel) || ischar(cfg.channel)
  cfg.channel = find(ismember(freq.label,cfg.channel));
elseif islogical(cfg.channel)
  cfg.channel = find(cfg.channel);
end   % otherwise, assume it already contains numeric indices

if isempty(cfg) || ~isfield(cfg,'trials') || isempty(cfg.trials) ...
    || strcmpi(cfg.trials,'all')
  cfg.trials = 1:dimsiz(1);
elseif islogical(cfg.trials) || ...
    (any(cfg.trials == 0) && all(cfg.trials == 0 || cfg.trials == 1))
  cfg.trials = find(cfg.trials);
end   % otherwise, assume it already contains numeric indices

%% preallocate output struct

stat = struct('time',freq.time, 'trialinfo',freq.trialinfo, 'dimord','rpt_chan_time', ...
  'fridge',NaN(dimsiz([1 2 4])), 'rpow',NaN(dimsiz([1 2 4])), ...
  'rprom',NaN(dimsiz([1 2 4])), 'rtun',NaN(dimsiz([1 2 4])));
stat.label = freq.label;  % cell array included above makes stat into a non-scalar structure

%% extract ridges

for tr = 1:numel(cfg.trials)
  for ch = 1:numel(cfg.channel)
    tfm = abs(squeeze(freq.powspctrm(tr,ch,:,:)));
    stat.fridge(tr,ch,:) = tfridge(tfm,freq.freq);
    for t = 1:numel(freq.time)
      stat.rpow(tr,ch,t) = sum(tfm(freq.freq >= (stat.fridge(tr,ch,t) - w) & ...
        freq.freq <= (stat.fridge(tr,ch,t) + w), t), 1, 'includenan');
      stat.rtun(tr,ch,t) = stat.rpow(tr,ch,t) ./ ...
        (sum(tfm(freq.freq >= (stat.fridge(tr,ch,t) - 3*w) & ...
        freq.freq <= (stat.fridge(tr,ch,t) + 3*w), t), 1, 'includenan') ...
        - stat.rpow(tr,ch,t));
    end
  stat.rprom(tr,ch,:) = stat.rpow(tr,ch,:)./shiftdim(sum(tfm,1,'includenan'),-1);
  end
end

%% check for appropriate handling of NaNs

if any(isnan([stat.rprom(:); stat.rpow(:); stat.rtun(:); stat.fridge(:)]))
  keyboard
end

%% save output variable, if desired
  
if isfield(cfg,'outputfile')
  save(cfg.outputfile,'stat')
end

end

