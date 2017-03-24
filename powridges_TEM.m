function [ stat ] = powridges_TEM( cfg,freq )
% POWRIDGES_TEM uses the Matlab function tfridge to identify the strongest
%   oscillation in each channel's raw power spectrum, even if it drifts across
%   frequencies over time (no penalty for changing frequencies works fine for
%   power, but not for coherence).
%
% INPUTS:
%   freq  = struct of ft_datatype_freq, with required fields:
%     powspctrm   = must be raw (unnormalized)
%     label, time, freq
%     cfg must contain historical data on generating call to ft_freqanalysis, as
%       it will be searched for tapsmofrq or other bandwidth-defining parameters
%
% OUTPUT:
%   stat  = struct of ft_dataype_timelock, with fields:
%     fridge  = peak frequency by timebin
%     rpow    = sum of power within +/-w of the ridge frequency by timebin
%     rprom   = rpow ./ total power per timebin



end

