function [output] = do_smoothT_OrigFear_TEM( spectype, r )
% DO_SMOOTHT_ORIGFEAR_TEM smooths and downsamples the time axis of any TFA,
% specified by spectype.
%
%   Depends on global variables defined in info_origfear.
%
% written 8/6/17 by Teresa E. Madsen, Ph.D.

%% check for input

if nargin == 0  % like when I just hit "Run and Time" in the Editor tab
  info_origfear;  % metadata may not have been already loaded by master script
  spectype  = 'coarseWav';  % freq output of do_[spectype]_origfear_TEM
  r         = 1;            % poster rat
end

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases  ...
  intervals blkedges blknames mainblocks blksof7names expected

%% create waitbar

wb = waitbar(0, ['Preparing to smooth and downsample time axes of ' spectype ...
  ' for rat #' num2str(ratT.ratnums(r))]);

%% loop through all .mat files in spectype folder

listing = dir([datafolder spectype filesep num2str(ratT.ratnums(r)) filesep ...
  '*.mat']);
comptime  = nan(size(listing));     % for each file
esttime   = 50;                     % estimated comptime (s) per file
% esttime = nanmean(comptime);      % average of past calculations
output    = nan(numel(listing),2);  % skewness before/after dB conversion

for fn = 1:numel(listing)
  starttime = tic;
  waitbar(sum(comptime(:),'omitnan')/(esttime.*numel(comptime)), wb, ...
    ['smoothing & downsampling time axis of ' listing(fn).name]);
  
  %% load inputfile, skipping to dB version if available
  
  inputfile = [listing(fn).folder filesep listing(fn).name];
  if contains(inputfile,'fourier') && ...
      existfile_TEM(strrep(inputfile,'fourier','powspctrm_dB'))
    inputfile = strrep(inputfile,'fourier','powspctrm_dB');
  elseif existfile_TEM(strrep(inputfile,'.mat','_dB.mat'))
    inputfile = strrep(inputfile,'.mat','_dB.mat');
  end
  outputfile = strrep(inputfile,[filesep spectype filesep],...
    [filesep 'smoothT' filesep]);   % change folder and filename
  outputfile = strrep(outputfile,'.mat',['_' spectype '_smoothT.mat']);
  if existfile_TEM(outputfile)
    warning(['outputfile already exists: ' outputfile(numel(datafolder):end)])
    continue  % skip to next file
  end
  
  freq = rmvlargefields_TEM(inputfile);
  tmpcfg = freq.cfg;
  while ~isfield(tmpcfg,'wavlen')
    if isfield(tmpcfg,'previous')
      if isstruct(tmpcfg.previous)
        tmpcfg = tmpcfg.previous;
      elseif iscell(tmpcfg.previous)
        tmpcfg = tmpcfg.previous{1};
      else
        error('unexpected datatype of tmpcfg.previous')
      end
    else
      error('wavlen not found in nested cfgs')
    end
  end
  wavlen = tmpcfg.wavlen;
  
  %% convert to powspctrm if necessary
  
  if contains(listing(fn).name,'fourier')
    inputfile = strrep(inputfile,'fourier','powspctrm');
    freq = ft_checkdata(freq,'cmbrepresentation','sparsewithpow');
  end
  
  switch freq.dimord
    case 'rpt_chan_freq_time'
      freq.powspctrm = shiftdim(freq.powspctrm,1);  % wrap trial dim to end
      freq.dimord = 'chan_freq_time';
      if contains(listing(fn).name,'Baseline')
        freq.time = freq.time(1):mean(diff(freq.time)): ...
          (freq.time(end)*size(freq.powspctrm,4));  % extrapolate time axis out (probably longer than necessary)
        freq.powspctrm = reshape(freq.powspctrm, ...
          size(freq.powspctrm,1),size(freq.powspctrm,2),[]);  % concatenate all time into 1 trial
        freq.time = freq.time(1:size(freq.powspctrm,3));  % trim to correct number of samples
      else
        assert(size(freq.powspctrm,4) == 1, 'multiple trials not expected except during baseline')
      end
    case 'chan_freq_time'
      % okay, do nothing
    otherwise
      error('unexpected dimord')
  end
  
  %% convert to dB if necessary
  
  if ~any(freq.powspctrm(:) <= 0) % && skewness(freq.powspctrm(:)) > 3
    output(fn,1) = skewness(freq.powspctrm(:));
    inputfile = strrep(inputfile,'.mat','_dB.mat');
    
    % faster to do this in two steps, otherwise it runs it one element at a time
    cfg = [];
    cfg.parameter   = 'powspctrm';
    cfg.operation   = 'log10';  
    freq = ft_math(cfg,freq);
    
    cfg.operation   = 'multiply';
    cfg.scalar      = 10;
    cfg.outputfile  = inputfile;
    freq = ft_math(cfg,freq);
    
    output(fn,2) = skewness(freq.powspctrm(:));
    if abs(output(fn,2)) > output(fn)
      warning('dB conversion may have made distribution *less* normal')
    end
  end
  
  if any(isnan(freq.powspctrm(:))) && ...             % when there are any NaNs,
      all(cellfun(@isempty,regexp(listing(fn).name, ...   % and the filename
      {'CS\+12ofConditioning\w*200\w*\.mat', ...      % doesn't match either of
      'CS\+12ofConditioning\w*338\w*\.mat'}, 'once')))  % these known exceptions
    warning('NaNs in converted powspctrm')
    figure; plotFTmatrix_TEM(struct('zlim','zeromax'),freq)
    keyboard  % pause to verify
  end
  
  %% replace acq powspctrm time/freq bins including shock artifact w/ NaNs
  
  if ~isempty(regexp(listing(fn).name,'CS\+1[1-7]ofConditioning\w*\.mat','once'))
    for f = 1:numel(freq.freq)
      badt = freq.time > 29.5 - wavlen(f)/2 & ...
        freq.time < 30 + wavlen(f)/2;   % so no time bins will include shock time
      freq.powspctrm(:,f,badt) = NaN;
    end
  end
  % figure; plotFTmatrix_TEM(struct('zlim','zeromax'),freq)
  
  %% smooth & downsample time axis
  
  twin = 10;
  tshift = 1;
  smthfreq = freq;
  smthfreq.time = (floor(freq.time(1)/tshift):ceil(freq.time(end)/tshift)) ...
    *tshift;   % 121 10s windows shifting by 1s
  smthfreq.powspctrm = nan(size(freq.powspctrm,1), ...
    numel(smthfreq.freq), numel(smthfreq.time));
  
  for f = 1:numel(smthfreq.freq)  % use median to preserve sharp changes & avoid biasing by skew,
    for t = 1:numel(smthfreq.time)
      tndx = abs(freq.time-smthfreq.time(t)) < twin/2;   % +/-5s
      if ~any(tndx)
        warning('no times selected')
        keyboard
      end
      smthfreq.powspctrm(:,f,t) = median(freq.powspctrm(:,f,tndx),3,'includenan');
    end  % include nan so no time periods overlap shock
    % for ch = 1:numel(smthfreq.label)
    % fig = figure; fig.WindowStyle = 'docked';
    % subplot(1,2,1); histfit(squeeze(freq.powspctrm(ch,f,:)));
    % title(['f = ' num2str(round(freq.freq(f),3,'significant')) ' Hz, skew = ' num2str(skewness(squeeze(freq.powspctrm(ch,f,:)))) ', before smoothing'])
    % subplot(1,2,2); autocorr(squeeze(freq.powspctrm(ch,f,:)),find(freq.time - freq.time(1) > 30,1,'first'))
    % fig = figure; fig.WindowStyle = 'docked';
    % subplot(1,2,1); histfit(squeeze(smthfreq.powspctrm(ch,f,:)));
    % title(['f = ' num2str(round(smthfreq.freq(f),3,'significant')) ' Hz, skew = ' num2str(skewness(squeeze(smthfreq.powspctrm(ch,f,:)))) ', after smoothing'])
    % subplot(1,2,2); autocorr(squeeze(smthfreq.powspctrm(ch,f,:)),30)
    % end
  end
  % figure; plotFTmatrix_TEM(struct('zlim','zeromax'),smthfreq)
  outputfile = strrep(inputfile,[filesep spectype filesep],...
    [filesep 'smoothT' filesep]);   % change folder and filename
  outputfile = strrep(outputfile,'.mat',['_' spectype '_smoothT.mat']);
  if existfile_TEM(outputfile)
    warning(['outputfile already exists: ' outputfile(numel(datafolder):end)])
    keyboard  % check before overwriting
  end
  
  %% save smoothed file
  
  freq = smthfreq;
  disp(['saving freq to ' outputfile(numel(datafolder):end)])
  save(outputfile,'freq');
  
  %% clear freq to conserve memory
  
  clearvars freq smthfreq
  
  %% update estimate of time to complete analysis
  
  comptime(fn) = toc(starttime);
  esttime = nanmean([esttime; comptime(fn)]); % average into estimate of how long each file should take
end

% output = comptime;
close(wb);
end
