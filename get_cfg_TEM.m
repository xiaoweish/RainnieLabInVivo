function [ cfg ] = get_cfg_TEM( analysis, expt )
% GET_CFG_TEM generates a cfg structure with appropriate defaults for a
%   particular analysis applied to a given expt.  See code for details.
%
% written March 9, 2017 by Teresa E. Madsen, Ph.D.

%% select parameters of interest by experiment

switch expt
  case 'OrigFear'
    toilim      = [-60 60];   % time range of interest, in seconds, needs equal time before & after 0
    twinlim     = [0.2 30];   % min/max length of time window to fit within a tone
    foilim      = [0.7 300];  % freq range of preamp
    linef       = 60;         % line noise frequency
    wlim        = [0.6 4];    % Hz, range of bandwidths for 0-60 Hz (f+/-w, for 3 tapers: 2/timwin)
    assert(wlim(1) < foilim(1), 'requested smoothing would include DC')
    flogres     = 20;         % log freq resolution in # of bins per power of 2
    fsample     = 1000;       % sampling frequency for LFPs
  otherwise
    error('experiment not yet defined')
end

%% create cfg for specific type of analysis 

switch analysis
  case 'gen'  % general parameters defined under "switch expt"
    fields = setdiff(who,{'analysis','expt'});  % exclude input arguments
    for f = 1:numel(fields)
      cfg.(fields{f}) = eval(fields{f});  % turn each variable into a cfg field
    end
    
  %% ft_freqanalysis
  case 'wav'  % input to ft_freqanalysis for wavelet-based time-freq analysis
    cfg.method = 'wavelet';   % need to compare speed & result with 'tfr'
    cfg.output = 'pow';   % only because I don't understand how wavelet coherence works...but then, I don't really understand wavelets at all
    cfg.keeptrials = 'no';  % refers to artifact-free sub-trials, tone trials should be passed separately
    cfg.foi = 2.^(ceil(log2(foilim(1))*flogres)/flogres:(1/flogres):log2(foilim(end)));
    cfg.width = floor(1/((cfg.foi(2)/cfg.foi(1))-1));   % separates foi by about 1 sf
    % standard deviations:  sf = cfg.foi ./ cfg.width;   st = 1 ./ (2*pi .* sf);
    cfg.gwidth = pi;  % makes the wavelet length = width # of periods for each foi
    cfg.wavlen = (cfg.gwidth .* cfg.width) ./ (pi .* cfg.foi);
    cfg.toi = toilim(1):min(cfg.wavlen)/2:toilim(2);  % time windows overlap by >= 50%
    cfg.pad = (2^nextpow2((range(cfg.toi)+max(cfg.wavlen))*fsample))/fsample;
     
  case 'mtmfft_movwin'  % input to custom function mtmfft_movwin_TEM.m for Chronux-like spectrograms & coherograms
    cfg.movwin = [2 0.2];   % window length & shift size (data is restructured into overlapping trials)
    cfg.method = 'mtmfft';  % this gives the whole spectrum with same freq resolution
    cfg.output = 'powandcsd';   % if multiple channels are passed together
    cfg.keeptrials = 'yes';     % refers to any unique rows of data.trialinfo
    cfg.pad = (2^nextpow2(cfg.movwin(1)*fsample))/fsample;
    cfg.foilim = [foilim(1) foilim(end)];   % full freq range of preamp filters
    cfg.tapsmofrq = max(wlim(1), 2/cfg.movwin(1));
    % don't care about bands narrower than +/-wlim(1), but remember that
    % in each artifact-free subtrial, ndatsample must be >= 2/cfg.tapsmofrq
    
  case 'mtmfft'  % for timeless spectra & coherence of whole subtrials
    cfg.method = 'mtmfft';  % this gives the whole spectrum with same freq resolution
    cfg.output = 'powandcsd';   % if multiple channels are passed together
    cfg.keeptrials = 'yes';     % refers to any unique rows of data.trialinfo
    cfg.pad = (2^nextpow2(twinlim*fsample))/fsample;
    cfg.foilim = [foilim(1) foilim(end)];   % full freq range of preamp filters
    cfg.tapsmofrq = max(wlim(1), 2/twinlim);
     
  case 'mtmconvol'  % input to ft_freqanalysis for their version of multi-taper time-frequency analysis
    cfg.method  = 'mtmconvol';
    cfg.output  = 'fourier';
    cfg.taper   = 'dpss';
    % to use a linear relationship between frequency & freq smoothing (w):
    % w = m*f + b;      b = w - m*f = w0 - m*0;       m = (w-b)/f = (w60-b)/60;
    b = wlim(1);            % 0.6 Hz smoothing at DC
    m = (wlim(2)-b)/linef;  % 0.0567 Hz change in smoothing per Hz change in foi
    cfg.foi = 2.^((round(log2(foilim(1))*flogres):round(log2(foilim(2))*flogres))./flogres);
    cfg.tapsmofrq = m.*cfg.foi + b;  % linear increase in smoothing between wlim(1) at DC & linefw(2) at 60 Hz
%     % to use a linear relationship between frequency index & temporal smoothing, 
%     % t = m*fI + b; b = t - m*fI = 2/w0 (- m*0?); m = (t-b)/f1 = (twinlim(1)-b)/numel(cfg.foi);
%     b = 2/wlim(1);  % 4s window length at fI(0), for 3 tapers (K=3), T=2/W
%     m = (twinlim(1)-b)/numel(cfg.foi); 	% -0.0216s change in winlen per element of foi
%     cfg.t_ftimwin = m.*(1:numel(cfg.foi)) + b; 	% for 3 tapers (K=3), T=2/W
    cfg.t_ftimwin = 4./cfg.tapsmofrq;   % same # of tapers per freq allows saving both trials & tapers
    cfg.toi = toilim(1):twinlim(1)/2:toilim(2);   % time windows overlap by >= 50%
    cfg.pad = (2^nextpow2((range(toilim)+cfg.t_ftimwin(1))*fsample))/fsample;
    
    %% BLnorm
  case 'FTdB'  % based on FieldTrip's cfg.baselinetype = 'dB';
    % standard decibel transform of power ratio
    cfg.baseline      = 'BLfreq';
    cfg.baselinecent  = 'mean';
    cfg.baselinetype  = 'relative';
    cfg.transtype     = 'dB';
    cfg.transorder    = 'after';
    
  case 'Zraw'  % for cohspctrm (limited to 0-1 range, not positively skewed)
    cfg.baseline      = 'BLfreq';
    cfg.baselinecent  = 'mean';
    cfg.baselinetype  = 'z-score';
    cfg.transtype     = 'none';
    cfg.transorder    = 'before';
    
  case 'ZdB'  % for powspctrm
    cfg.baseline      = 'BLfreq';
    cfg.baselinecent  = 'mean';
    cfg.baselinetype  = 'z-score';
    cfg.transtype     = 'dB';
    cfg.transorder    = 'before';
    
  otherwise
    error('type not yet defined')
end

end
