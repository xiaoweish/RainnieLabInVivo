function [freq] = mtmfft_movwin_TEM(cfg,data)
% MTMFFT_MOVWIN_TEM applies ft_freqanalysis with method 'mtmfft' to moving
%     windows (data restructured into overlapping sub-trials), turning a
%     time-free spectrum technique into a time-frequency analysis to
%     produce spectrograms and/or coherograms
%
%   INPUTS:
%     cfg structure should contain all info required for ft_freqanalysis
%       with cfg.method = 'mtmfft'; plus the field:
%         'movwin' = [window length, shift size]; both in units of time (s)
%
%     data should be in the format specified by ft_datatype_raw, already
%       trimmed to the time of interest +/- half a window length.  Real
%       trials (e.g., tone-triggered) that should be retained in output
%       must have unique identifiers in data.trialinfo.  Artifacts can be
%       replaced by NaNs on a per-channel basis.  Can be read from
%       cfg.inputfile.
%
%   OUTPUT:
%     freq will be in the format usually output from ft_freqanalysis with
%       cfg.method = 'mtmconvol'; with the fake sub-trials converted back
%       into a time axis.  Can be written to cfg.outputfile.
%
% written 3/7/17 by Teresa E. Madsen

%% check inputs & load data if needed

if nargin == 2
  assert(~isfield(cfg,'inputfile') || isempty(cfg.inputfile), ...
    'either pass data as the 2nd input or include cfg.inputfile, but not both')
else
  load(cfg.inputfile)
  cfg = rmfield(cfg,'inputfile');
end

if isfield(cfg,'outputfile') && ~isempty(cfg.outputfile)
  outputfile = cfg.outputfile;
  cfg = rmfield(cfg,'outputfile');
end

trlinfo = unique(data.trialinfo,'rows');

%% restructure into moving windows as trials
    
    cfgtmp = [];
    cfgtmp.length  = cfg.movwin(1);
    cfgtmp.overlap = (cfg.movwin(1)-cfg.movwin(2))/cfg.movwin(1);
    
    tmpdat = ft_redefinetrial(cfgtmp, data);
    
    %% calculate spectra
    
    cfg = mtmf;
    freq = ft_freqanalysis(cfg, tmpdat);
    
end

