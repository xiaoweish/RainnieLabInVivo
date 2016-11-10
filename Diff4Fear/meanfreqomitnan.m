function freq = meanfreqomitnan(cfg,varargin)
%MEANFREQOMITNAN uses ft_freqgrandaverage to aggregate trials/subjects, but
% does the averaging outside of that function in order to omit NaNs.
%   Inputs are exactly like ft_freqgrandaverage.
%
%   by TEM 11/10/16

if ~isfield(cfg,'parameter') || isempty(cfg.parameter)
  cfg.parameter = 'powspctrm';
end
if isfield(cfg,'outputfile') && ~isempty(cfg.outputfile)
  outputfile = cfg.outputfile;
  cfg = rmfield(cfg,'outputfile');
end
cfg.keepindividual 	= 'yes';

if isempty(varargin)
  freq = ft_freqgrandaverage(cfg);
else
  freq = ft_freqgrandaverage(cfg,varargin);
end

dimtok = strsplit(freq.dimord,'_');

freq.(cfg.parameter) = shiftdim(mean(freq.(cfg.parameter),1,'omitnan'), 1);
freq.dimord = strjoin(dimtok(2:end),'_');
       
if exist('outputfile','var') && ~isempty(outputfile)
  disp(['Saving averaged data to ' outputfile])
  save(outputfile,'freq');
end
          
end

