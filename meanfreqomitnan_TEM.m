function freq = meanfreqomitnan_TEM(cfg,varargin)
%MEANFREQOMITNAN_TEM uses ft_freqgrandaverage to aggregate trials/subjects, but
% does the averaging outside of that function in order to omit NaNs.
%   Inputs are exactly like ft_freqgrandaverage.
%
% written 4/20/17 by Teresa E. Madsen, Ph.D.

%% adjust cfg for ft_freqgrandaverage

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
  cfg.parameter = 'powspctrm';
end
if ~isfield(cfg,'tol') || isempty(cfg.tol)
  cfg.tol = 0.01;   % applies to both freq & time
end
if isfield(cfg,'outputfile') && ~isempty(cfg.outputfile)
  outputfile = cfg.outputfile;
  cfg = rmfield(cfg,'outputfile');
end
cfg.keepindividual 	= 'yes';

%% check time & freq axes for equality within tolerance & remove rptdim

if isempty(varargin)
  foi = cell(size(cfg.inputfile));
  toi = cell(size(cfg.inputfile));
  for k = 1:numel(cfg.inputfile)
    S = load(cfg.inputfile{k});   % only one will be in memory at a time
    foi{k} = S.freq.freq;
    toi{k} = S.freq.time;
    if ~isempty(strfind(S.freq.dimord, 'rpt'))
      dimord = split(S.freq.dimord,'_');
      rptdim = ismember(dimord,'rpt');
      dimsiz = size(S.freq.(cfg.parameter));
      assert(dimsiz(rptdim) == 1, ...   % otherwise...
        'multiple trials are not allowed in any input to ft_freqgrandaverage')
      assert(find(rptdim) == 1, 'unexpected dimord')
      S.freq.(cfg.parameter) = squeeze(S.freq.(cfg.parameter));
      S.freq.dimord = join(dimord(2:end,'_'));
      varargin{k} = S.freq;   % keep in memory rather than resaving to file
    end
  end
else
  foi = cell(size(varargin));
  toi = cell(size(varargin));
  for k = 1:numel(varargin)
    foi{k} = varargin{k}.freq;
    toi{k} = varargin{k}.time;
    if ~isempty(strfind(varargin{k}.dimord, 'rpt'))
      dimord = split(varargin{k}.dimord,'_');
      rptdim = ismember(dimord,'rpt');
      dimsiz = size(varargin{k}.(cfg.parameter));
      assert(dimsiz(rptdim) == 1, ...   % otherwise...
        'multiple trials are not allowed in any input to ft_freqgrandaverage')
      assert(find(rptdim) == 1, 'unexpected dimord')
      varargin{k}.(cfg.parameter) = squeeze(varargin{k}.(cfg.parameter));
      varargin{k}.dimord = join(dimord(2:end,'_'));
    end
  end
end

if ~isequal(foi{:})
  for k = 2:numel(foi)
    assert(all(ismembertol(foi{1}, foi{k}, cfg.tol)) || ...
      all(ismembertol(foi{k}, foi{1}, cfg.tol)), ...
      'frequency axes don''t match')  % if both are false, throw error w/ this message
  end
end
if ~isequal(toi{:})
  for k = 2:numel(toi)
    assert(all(ismembertol(toi{1}, toi{k}, cfg.tol)) || ...
      all(ismembertol(toi{k}, toi{1}, cfg.tol)), ...
      'time axes don''t match')  % if both are false, throw error w/ this message
  end
end

%% pass to ft_freqgrandaverage

if isempty(varargin)
  freq = ft_freqgrandaverage(cfg);
else
  freq = ft_freqgrandaverage(cfg,varargin);
end

%% average across subjects

dimtok = strsplit(freq.dimord,'_');

freq.(cfg.parameter) = shiftdim(mean(freq.(cfg.parameter),1,'omitnan'), 1);
freq.dimord = strjoin(dimtok(2:end),'_');

%% save outputfile

if exist('outputfile','var')
  disp(['Saving averaged data to ' outputfile])
  save(outputfile,'freq');
end

end

