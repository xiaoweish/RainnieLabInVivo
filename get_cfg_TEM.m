function [ cfg ] = get_cfg_TEM( analysis, expt )
% GET_CFG_TEM generates a cfg structure with appropriate defaults for a
%   particular analysis applied to a given expt.  See code for details.
%
% written March 9, 2017 by Teresa E. Madsen, Ph.D.

%% select parameters of interest by experiment

switch expt
  case 'OrigFear'
    toilim      = [-60 60];   % time range of interest, in seconds, needs equal time before & after 0 for actvsbl
    twinlim     = [0.2 30];   % min/max length of time window to fit within a tone
    foilim      = [0.7 300];  % full freq range of preamp, adjust later so foi(1) > tapsmofrq(1)
    linef       = 60;         % line noise frequency, which we don't want included in narrow mid gamma band around 45-60 Hz
    wlim        = [0.7 7];    % Hz, range of preferred bandwidths for 0-60 Hz (f+/-w, for 3 tapers: 2/timwin)
    flogres     = 20;         % log freq resolution in # of bins per power of 2
    fsample     = 1000;       % sampling frequency for LFPs
  otherwise
    error('experiment not yet defined')
end

%% create cfg for specific type of analysis 

cfg = [];
switch analysis
  case 'gen'  % general parameters defined under "switch expt"
    fields = setdiff(who,{'analysis','expt'});  % exclude input arguments
    for f = 1:numel(fields)
      cfg.(fields{f}) = eval(fields{f});  % turn each variable into a cfg field
    end
    
  %% ft_freqanalysis
  case 'wav'  % input to ft_freqanalysis for wavelet-based time-freq analysis
    cfg.method = 'wavelet';   % need to compare speed & result with 'tfr'
    cfg.output = 'fourier';
    cfg.keeptrials = 'yes';
    cfg.pad = (2^nextpow2(range(toilim)*fsample))/fsample;
    if cfg.pad-range(toilim) > twinlim(1)
      twinlim(end) = min(twinlim(end),cfg.pad-range(toilim));
    end
    cfg.foi = 2.^(ceil(log2(foilim(1))*flogres)/flogres:(1/flogres):log2(foilim(end)));
    cfg.width = round(linef/wlim(2));  % 9 smooths by +/-6.66 Hz at 60 Hz
    % standard deviations:
    sf = cfg.foi ./ cfg.width;   % st = 1 ./ (2*pi .* sf);
    if any(sf(2:end) < diff(cfg.foi))
      error('higher resolution of cfg.foi values needed for this cfg.width')
    end
    cfg.foi(cfg.foi - sf < 0) = [];   % requested smoothing would include DC
    cfg.foi(cfg.foi + sf > foilim(end)) = [];   % would be smoothed beyond range of interest
    cfg.gwidth = pi;  % increases time smoothing w/out affecting freq smoothing,
    % pi here makes the wavelet length = width # of periods for each foi, must be >= 3
    cfg.wavlen = (cfg.gwidth .* cfg.width) ./ (pi .* cfg.foi);  % just FYI, not needed by ft_freqanalysis
    if any(cfg.wavlen > twinlim(end))   % requested smoothing would require excessively long wavelets
      cfg.foi(cfg.wavlen > twinlim(end)) = [];
      cfg.wavlen(cfg.wavlen > twinlim(end)) = [];
    end
    tstep = floor(cfg.wavlen(end)/2*fsample)/fsample;   % next smaller # of samples, from half the shortest wavelet length,
    cfg.toi = toilim(1):tstep:toilim(2);  % allowing time windows to overlap by >= 50%
     
  case 'coarseWav'  % input to ft_freqanalysis for wavelet-based time-freq analysis
    cfg.method = 'wavelet';   % need to compare speed & result with 'tfr'
    cfg.output = 'fourier';
    cfg.keeptrials = 'yes';
    cfg.pad = (2^nextpow2(range(toilim)*fsample))/fsample;
    if cfg.pad-range(toilim) > twinlim(1)
      twinlim(end) = min(twinlim(end),cfg.pad-range(toilim));
    end
    cfg.foi = 2.^(ceil(log2(foilim(1))*flogres)/flogres:(1/flogres):log2(foilim(end)));
    cfg.width = 3;  % smooths by +/-1Hz @ 3Hz, +/-20Hz @ 60Hz, +/-50Hz @ 150Hz
    % standard deviations:
    sf = cfg.foi ./ cfg.width;   % st = 1 ./ (2*pi .* sf);
    if any(sf(2:end) < diff(cfg.foi))
      error('higher resolution of cfg.foi values needed for this cfg.width')
    end
    cfg.foi(cfg.foi - sf < 0) = [];   % requested smoothing would include DC
    cfg.foi(cfg.foi + sf > foilim(end)) = [];   % would be smoothed beyond range of interest
    cfg.gwidth = 8;  % increases time smoothing w/out affecting freq smoothing,
    % pi here makes the wavelet length = width # of periods for each foi, must be >= 3
    cfg.wavlen = (cfg.gwidth .* cfg.width) ./ (pi .* cfg.foi);  % just FYI, not needed by ft_freqanalysis
    if any(cfg.wavlen > twinlim(end))   % requested smoothing would require excessively long wavelets
      cfg.foi(cfg.wavlen > twinlim(end)) = [];
      cfg.wavlen(cfg.wavlen > twinlim(end)) = [];
    end
    tstep = floor(cfg.wavlen(end)/2*fsample)/fsample;   % starting from half the
    while rem(range(toilim),tstep) ~= 0         % shortest wavelet length, tstep
      tstep = tstep - 1/fsample;      % should be the next smaller # of samples,
    end                     % that divides evenly into the time range, allowing
    cfg.toi = toilim(1):tstep:toilim(2);  % time windows to overlap by >= 50%
     
  case 'medWav'  % medium frequency smoothing (close to defaults)
    cfg.method = 'wavelet';   % need to compare speed & result with 'tfr'
    cfg.output = 'fourier';
    cfg.keeptrials = 'yes';
    cfg.pad = (2^nextpow2(range(toilim)*fsample))/fsample;
    if cfg.pad-range(toilim) > twinlim(1)
      twinlim(end) = min(twinlim(end),cfg.pad-range(toilim));
    end
    cfg.foi = 2.^(ceil(log2(foilim(1))*flogres)/flogres:(1/flogres):log2(foilim(end)));
    cfg.width = 6;  % smooths by +/-0.25Hz @ 1.5Hz, +/-10Hz @ 60Hz, +/-40Hz @ 240Hz
    % standard deviations:
    sf = cfg.foi ./ cfg.width;   % st = 1 ./ (2*pi .* sf);  % this still seems to be the real temporal smoothing factor
    if any(sf(2:end) < diff(cfg.foi))
      error('higher resolution of cfg.foi values needed for this cfg.width')
    end
    cfg.foi(cfg.foi - sf < 0) = [];   % requested smoothing would include DC
    cfg.foi(cfg.foi + sf > foilim(end)) = [];   % would be smoothed beyond range of interest
    cfg.gwidth = 4;  % increases time smoothing (slightly??) w/out affecting freq smoothing,
    % pi here makes the wavelet length = width # of periods for each foi, must be >= 3
    cfg.wavlen = (cfg.gwidth .* cfg.width) ./ (pi .* cfg.foi);  % just FYI, not needed by ft_freqanalysis
    if any(cfg.wavlen > twinlim(end))   % requested smoothing would require excessively long wavelets
      cfg.foi(cfg.wavlen > twinlim(end)) = [];
      cfg.wavlen(cfg.wavlen > twinlim(end)) = [];
    end
    tstep = floor(cfg.wavlen(end)/2*fsample)/fsample;   % starting from half the
    while rem(range(toilim),tstep) ~= 0         % shortest wavelet length, tstep
      tstep = tstep - 1/fsample;      % should be the next smaller # of samples,
    end                     % that divides evenly into the time range, allowing
    cfg.toi = toilim(1):tstep:toilim(2);  % time windows to overlap by >= 50%
     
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
    cfg.pad = (2^nextpow2(twinlim(end)*fsample))/fsample;
    cfg.foilim = [foilim(1) foilim(end)];   % full freq range of preamp filters
    cfg.tapsmofrq = max(wlim(1), 2/twinlim(end));
     
  case 'mtmconvol'  % input to ft_freqanalysis for their version of multi-taper time-frequency analysis
    cfg.method  = 'mtmconvol';
    cfg.output  = 'fourier';
    cfg.taper   = 'dpss';
    cfg.pad = (2^nextpow2(range(toilim)*fsample))/fsample;
    if cfg.pad-range(toilim) > twinlim(1)
      twinlim(end) = min(twinlim(end),cfg.pad-range(toilim));
    end
    % to use a linear relationship between frequency & freq smoothing (w):
    % w = m*f + b;      b = w - m*f = w0 - m*0;       m = (w-b)/f = (w60-b)/60;
    b = wlim(1);            % 0.7 Hz smoothing at DC
    m = (wlim(2)-b)/linef;  % 0.105 Hz change in smoothing per Hz change in foi
    cfg.foi = 2.^(ceil(log2(foilim(1))*flogres)/flogres:(1/flogres):log2(foilim(end)));
    cfg.tapsmofrq = m.*cfg.foi + b;  % linear increase in smoothing between wlim(1) at DC & linefw(2) at 60 Hz
    omit = cfg.foi - cfg.tapsmofrq <= 0;   % requested smoothing would include DC
    omit = omit | cfg.foi + cfg.tapsmofrq > foilim(end);   % would be smoothed beyond range of interest
    cfg.t_ftimwin = 4./cfg.tapsmofrq;   % same # of tapers (5) per freq allows saving both trials & tapers
    omit = omit | cfg.t_ftimwin > twinlim(end);   % would require excessively long time windows
    if any(omit)
      cfg.foi(omit) = [];
      cfg.tapsmofrq(omit) = [];
      cfg.t_ftimwin(omit) = [];
    end
    tstep = floor(cfg.t_ftimwin(end)/2*fsample)/fsample;   % next smaller # of samples, from half the shortest wavelet length,
    cfg.toi = toilim(1):tstep:toilim(2);  % allowing time windows to overlap by >= 50%
    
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
    
    %% Cross-Frequency Coupling
  case 'KL-MI'
    cfg.freqlow    = foilim(1):wlim(1):20-wlim(1);      % phase frequencies
    cfg.freqhigh   = 20+2*wlim(2):2*wlim(2):foilim(2);  % amplitude frequencies
    cfg.method     = 'mi';    % KL Modulation Index, *NOT* z-score normalized
    cfg.keeptrials = 'yes';   % must be short enough to lose the time axis in 
% this calculation, i.e., whatever length of time we expect CFC to be stationary
% as the output will have dimord = 'rpt_chan_freqlow_freqhigh'
    
  otherwise
    error('type not yet defined')
end

end
