function [freq] = mtmfft_movwin(cfg,data)
% MTMFFT_MOVWIN applies ft_freqanalysis with method 'mtmfft' to moving
%     windows (data restructured into overlapping trials), turning a
%     time-free spectrum technique into a time-frequency analysis to
%     produce spectrograms and/or coherograms
%
%   INPUTS:
%     cfg structure should contain all info required for ft_freqanalysis,
%       plus the field:
%         'movwin' = [window length, shift size]; both in units of time (s)
%     data should be in the format specified by ft_datatype_raw, with real
%       trials (i.e., tone-triggered), artifacts can be replaced by NaNs on
%       a per-channel basis
%
% written 3/7/17 by Teresa E. Madsen



end

