function [cfg] = plotFTmatrix_TEM(cfg, freq)
% PLOTFTMATRIX_TEM is a simplified custom implementation of ft_singleplotTFR or
%   ft_multiplotTFR, so inputs should be similar, but the graphs will have
%   properly labeled axes.
%
% Additional optional cfg fields include:
%   fticks  = frequency values where tick marks should be placed
%   tticks  = time values where tick marks should be placed
%   cticks  = color axis values where tick marks should be placed
%   nticks  = 1x2 vector of integers representing the min & max # of tick marks
%             to be generated automatically if any of the above are omitted
%             (default depends on # of subplots)
%
% written 5/3/17 by Teresa E. Madsen, Ph.D.

%% check inputs / assign defaults

if isempty(cfg) || ~isfield(cfg,'channel') || isempty(cfg.channel)
  cfg.channel = 'all';
end

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
    cfg.parameter = fieldnames(freq);
    fbytes = zeros(size(cfg.parameter));
    for f = 1:numel(cfg.parameter)
      if isnumeric(freq.(cfg.parameter{f}))
        tmpfield = freq.(cfg.parameter{f});   %#ok<NASGU> passed as string
        S = whos('tmpfield');
        fbytes(f) = S.bytes;
      end
    end
    [~,bigI] = sort(fbytes,'descend');
    cfg.parameter = cfg.parameter{bigI(1)};
end

freq.(cfg.parameter) = real(freq.(cfg.parameter));

if ismember(cfg.parameter,{'cohspctrm','crsspctrm'})
  chnames = 'labelcmb';
else
  chnames = 'label';
end

assert(isfield(freq, chnames), 'channel name field is not present in freq')

if ischar(cfg.channel) && strcmp(cfg.channel,'all')
  cfg.channel = 1:size(freq.(chnames),1);
elseif ~isnumeric(cfg.channel)  % otherwise, assume they're indices
  [~,cfg.channel] = ismember(cfg.channel,freq.(chnames),'rows');
end

%% set plot parameters

numplot = numel(cfg.channel);
nrows = floor(sqrt(numplot));
ncols = ceil(numplot/nrows);

dimord = strsplit(freq.dimord,'_');
chdim = find(startsWith(dimord,'chan'));
fdim = find(strcmp(dimord,'freq'));
tdim = find(strcmp(dimord,'time'));
if numel([chdim fdim tdim]) ~= 3 || any([chdim fdim tdim] ~= 1:3)
  error('not fully implemented yet')
end

%% decide on ideal # of ticks per axis

if ~isfield(cfg,'nticks') || isempty(cfg.nticks)
  switch nrows
    case 1;     cfg.nticks = [8 15];
    case 2;     cfg.nticks = [7 13];
    case 3;     cfg.nticks = [6 11];
    case 4;     cfg.nticks = [5 9];
    case 5;     cfg.nticks = [4 7];
    otherwise;  cfg.nticks = [3 5]; 
  end
end

%% choose ticks for freqency axis

if ~isfield(cfg,'fticks') || isempty(cfg.fticks)
  linspc = diff(freq.freq);
  logspc = freq.freq(2:end)./freq.freq(1:end-1);
  if ~isfield(cfg,'tol') || isempty(cfg.tol)
    cfg.tol = 0.01;
  end
  if ~any(abs(linspc-mean(linspc)) > cfg.tol) % linear spacing
    faxis = freq.freq;
    cfg.fticks = [];
  else
    faxis = 1:numel(freq.freq);
    if ~any(abs(logspc-mean(logspc)) > cfg.tol) % log spacing
      P = unique(nextpow2(freq.freq));
      while numel(P) < cfg.nticks(1)
        P = unique([P-diff(P(1:2))/2; P]);
      end
      while numel(P) > cfg.nticks(2)
        P = P(1:2:end);
      end
      cfg.fticks = unique(round(2.^P));
    else  % linearly space nticks indices throughout freq.freq
      ftickI = round(linspace(nearest(freq.freq,1),numel(freq.freq), ...
        round(mean(cfg.nticks))));
      cfg.fticks = unique(round(freq.freq(ftickI)));
    end
  end
else
  faxis = freq.freq;
end

ftickI = zeros(size(cfg.fticks));
for f = 1:numel(cfg.fticks)
  ftickI(f) = nearest(freq.freq,cfg.fticks(f));
end
cfg.fticks = unique(round(freq.freq(ftickI)));
ftickI = unique(ftickI);

%% choose ticks for time axis

if ~isfield(cfg,'tticks') || isempty(cfg.tticks)
  if freq.time(1) < 0 && freq.time(end) > 0   % 0 should be a tick
    t = gcd(round(freq.time(end)),round(-freq.time(1)));  % might be stimulus duration
    if range(freq.time)/t < (cfg.nticks(2) - 1)  % should also be a tick
      if range(freq.time)/t < (cfg.nticks(1) - 1)
        td = floor(t/(range(freq.time)/(cfg.nticks(2) - 1)));
        while rem(t,td) ~= 0 && td > 1
          td = td - 1;
        end
        t = t/td;
      end
      cfg.tticks = (ceil(freq.time(1)/t):floor(freq.time(end)/t))*t;
    else
      cfg.tticks = unique(round(linspace(0,round(freq.time(end)), ...
        round(mean(cfg.nticks)*freq.time(end)/range(freq.time)))));
      cfg.tticks = unique(round([0:-mean(diff(cfg.tticks)):round(freq.time(1)) ...
        cfg.tticks]));
    end
  else
    cfg.tticks = unique(round(linspace(round(freq.time(1)),round(freq.time(end)), ...
      round(mean(cfg.nticks)))));
  end
end

%% choose ticks for color axis (power, coherence, etc.)

crange = [min(min(freq.(cfg.parameter),[],3),[],2) ...
    max(max(freq.(cfg.parameter),[],3),[],2)];
  
if ~isfield(cfg,'cticks') || isempty(cfg.cticks)
  if all(crange(:,2) < abs(crange(:,1)))
    crange(:,1) = -crange(:,2);   % coloraxis should be symmetrical around 0 
    cfg.cticks = unique(round(linspace(0, ...   % and include 0
      round(max(crange(:,2))), round(mean(cfg.nticks)/2) + 1)));
    cfg.cticks = unique(round([0:-mean(diff(cfg.cticks)):round(min(crange(:,1))) ...
      cfg.cticks]));
  else
    cfg.cticks = unique(round(linspace(round(min(crange(:,1))), ...
      round(max(crange(:,2))), round(mean(cfg.nticks)))));
  end
end

%% plot

clf;

for ch = 1:numplot
  subplot(nrows,ncols,ch);
  imagesc(freq.time, faxis, squeeze(freq.(cfg.parameter)(ch,:,:)));
  axis xy; colormap(jet); colorbar;
  caxis([cfg.cticks(1) cfg.cticks(end)])
  if ~isempty(ftickI)
    yticks(ftickI)
    yticklabels(cellstr(num2str(cfg.fticks')));
  end
  xticks(cfg.tticks); set(gca,'TickDir','out')
  title(strjoin({freq.(chnames){ch,:}},' vs. '))
  xlabel('Time from Tone Onset (s)')
  ylabel('Frequency (Hz)')
  if nrows > 7
      set(gca,'FontSize',4)
  elseif nrows > 5
      set(gca,'FontSize',6)
  elseif nrows > 3
      set(gca,'FontSize',8)
  end
end
end
