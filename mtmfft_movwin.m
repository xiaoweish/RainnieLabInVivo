function [freq] = mtmfft_movwin(cfg,data)
% MTMFFT_MOVWIN applies ft_freqanalysis with method 'mtmfft' to moving
%     windows (data restructured into overlapping sub-trials), turning a
%     time-free spectrum technique into a time-frequency analysis to
%     produce spectrograms and/or coherograms
%
%   INPUTS:
%     cfg structure should contain all info required for ft_freqanalysis
%       with cfg.method = 'mtmfft'; plus the fields:
%         'movwin' = [window length, shift size]; both in units of time (s)
%
%     data should be in the format specified by ft_datatype_raw, with real
%       trials (i.e., tone-triggered) already trimmed to the time of
%       interest +/- half a window length.  Artifacts can be replaced by
%       NaNs on a per-channel basis.  Can be read from cfg.inputfile.
%
%   OUTPUT:
%     freq will be in the format usually output from ft_freqanalysis with
%       cfg.method = 'mtmconvol'; with the fake sub-trials converted back
%       into a time axis.  Can be written to cfg.outputfile.
%
% written 3/7/17 by Teresa E. Madsen

%% load data if needed

if nargin < 2
  load(cfg.inputfile)
end

%% append unique trial #s to data.trialinfo if necessary

if size(unique(data.trialinfo,'rows'),1) ~= size(data.trialinfo,1)
  warning('unique trial identifiers required - appending trial #s to data.trialinfo')
  data.trialinfo(:,end+1) = (1:size(data.trialinfo,1))';
end

%% restructure into moving windows as trials
    
    cfgtmp = [];
    cfgtmp.length  = cfg.movwin(1);
    cfgtmp.overlap = (cfg.movwin(1)-cfg.movwin(2))/cfg.movwin(1);
    
    tmpdat = ft_redefinetrial(cfgtmp, data);
    
    
end

