function [cfg] = plotFTmatrix_TEM(cfg, freq)
% PLOTFTMATRIX_TEM is a simplified custom implementation of ft_singleplotTFR or
%   ft_multiplotTFR, so inputs should be similar, but the graphs will have
%   properly labeled axes.
%
% written 5/3/17 by Teresa E. Madsen, Ph.D.

%% check inputs / assign defaults

if isempty(cfg) || ~isfield(cfg,'channel') || isempty(cfg.channel)
  cfg.channel = 'all';
end

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
  if isfield(freq,'powspctrm')
    cfg.parameter = 'powspctrm';
  elseif isfield(freq,'cohspctrm')
    cfg.parameter = 'cohspctrm';
  else
    error('unable to determine cfg.parameter')
  end
end

if ~isfield(cfg,'chnames') || isempty(cfg.chnames)
  switch cfg.parameter
    case 'powspctrm'
      cfg.chnames = 'label';
    case 'cohspctrm'
      cfg.chnames = 'labelcmb';
    otherwise
      error('unable to determine channel name field')
  end
end

assert(isfield(freq,cfg.chnames),'channel name field is not present in freq')

if strcmp(cfg.channel,'all')
  cfg.channel = 1:size(freq.(cfg.chnames),1);
else
  [~,cfg.channel] = ismember(cfg.channel,freq.(cfg.chnames),'rows');
end

if ~isfield(cfg,'tol') || isempty(cfg.tol)
  cfg.tol = 0.01;
end

if ~isfield(cfg,'fticks') || isempty(cfg.fticks)
  linspc = diff(freq.freq);
  logspc = freq.freq(2:end)./freq.freq(1:end-1);
  if ~any(abs(linspc-mean(linspc)) > cfg.tol) % linear spacing
    faxis = freq.freq;
    cfg.fticks = [];
  else
    faxis = 1:numel(freq.freq);
    if ~any(abs(logspc-mean(logspc)) > cfg.tol) % log spacing
      P = unique(nextpow2(freq.freq));
      while numel(P) < 8  % results in 8 to 15 tick values
        P = unique([P-diff(P(1:2))/2; P]);
      end
      cfg.fticks = unique(round(2.^P));
    else  % linearly space 12 indices throughout freq.freq
      ftickI = round(linspace(nearest(freq.freq,1),numel(freq.freq),12));
      cfg.fticks = unique(round(freq.freq(ftickI)));
    end
  end
end

%% plan figure

ftickI = zeros(size(cfg.fticks));
for f = 1:numel(cfg.fticks)
  ftickI(f) = nearest(freq.freq,cfg.fticks(f));
end
cfg.fticks = unique(round(freq.freq(ftickI)));
ftickI = unique(ftickI);

numplot = numel(cfg.channel);
sprows = floor(sqrt(numplot));
spcols = ceil(numplot/sprows);

dimord = strsplit(freq.dimord,'_');
chdim = find(startsWith(dimord,'chan'));
if chdim > 1
  error('not fully implemented yet')
end

%% plot

for ch = 1:numplot
  subplot(sprows,spcols,ch);
  imagesc(freq.time, faxis, squeeze(freq.(cfg.parameter)(ch,:,:)));
  axis xy; colormap(jet); colorbar;
  caxis([-max(freq.(cfg.parameter)(:)) max(freq.(cfg.parameter)(:))])
  if ~isempty(ftickI)
    yticks(ftickI)
    yticklabels(cellstr(num2str(cfg.fticks)));
  end
  title([freq.(cfg.parameter) ' for ' strjoin({freq.(chnames){ch,:}},' vs. ')])
  xlabel('Time from Tone Onset (s)')
  ylabel('Frequency (Hz)')
end

keyboard
end
