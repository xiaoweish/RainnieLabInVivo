function [output] = do_fRidge_OrigFear_TEM( spectype, r )
% DO_FRIDGE_ORIGFEAR_TEM detects the dynamic peak frequency of any TFA,
% specified by spectype.
%
%   Depends on global variables defined in info_origfear.
%
% written 8/9/17 by Teresa E. Madsen, Ph.D.

%% check for input

if nargin == 0  % like when I just hit "Run and Time" in the Editor tab
  info_origfear;  % metadata may not have been already loaded by master script
  spectype  = 'sharpWav';   % freq output of do_[spectype]_origfear_TEM
  r         = 1;            % poster rat
end

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases  ...
  intervals blkedges blknames mainblocks blksof7names expected

%% create waitbar

wb = waitbar(0, ['Preparing to detect frequency ridges in ' spectype ...
  ' for rat #' num2str(ratT.ratnums(r))]);

%% loop through all .mat files in spectype folder

listing = dir([datafolder spectype filesep num2str(ratT.ratnums(r)) filesep ...
  '*.mat']);
comptime  = nan(size(listing));     % for each file
esttime   = 50;                     % estimated comptime (s) per file
% esttime = nanmean(comptime);      % average of past calculations
% output    = nan(numel(listing),2);  % skewness before/after dB conversion

for fn = 1:numel(listing)
  starttime = tic;
  waitbar(sum(comptime(:),'omitnan')/(esttime.*numel(comptime)), wb, ...
    ['detecting fRidge in ' listing(fn).name]);
  
  %% load inputfile, skipping dB files
  
  inputfile = [listing(fn).folder filesep listing(fn).name];
  if contains(inputfile,'dB')
    continue  % to next file, fridge needs raw power
  end
%   if contains(inputfile,'fourier') && ...
%       existfile_TEM(strrep(inputfile,'fourier','powspctrm'))
%     inputfile = strrep(inputfile,'fourier','powspctrm');
%   end
  outputfile = strrep(inputfile,[filesep spectype filesep],...
    [filesep 'fRidge' filesep]);   % change folder and filename
  outputfile = strrep(outputfile,'.mat',['_' spectype '_fRidge.mat']);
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
  
%   if contains(listing(fn).name,'fourier')
%     inputfile = strrep(inputfile,'fourier','powspctrm');
%     freq = ft_checkdata(freq,'cmbrepresentation','sparsewithpow');
%   end

if isfield(freq,'powspctrm')
  parameter = 'powspctrm';
elseif isfield(freq,'fourierspctrm')
  parameter = 'fourierspctrm';
else
  error('unknown parameter')
end
  
  switch freq.dimord
    case {'rpt_chan_freq_time','rpttap_chan_freq_time'}
      freq.(parameter) = shiftdim(freq.(parameter),1);  % wrap trial dim to end
      freq.dimord = 'chan_freq_time';
      if contains(listing(fn).name,'Baseline')
        freq.time = freq.time(1):mean(diff(freq.time)): ...
          (freq.time(end)*size(freq.(parameter),4));  % extrapolate time axis out (probably longer than necessary)
        freq.(parameter) = reshape(freq.(parameter), ...
          size(freq.(parameter),1),size(freq.(parameter),2),[]);  % concatenate all time into 1 trial
        freq.time = freq.time(1:size(freq.(parameter),3));  % trim to correct number of samples
      else
        assert(size(freq.(parameter),4) == 1, 'multiple trials not expected except during baseline')
      end
    case 'chan_freq_time'
      % okay, do nothing
    otherwise
      error('unexpected dimord')
  end
  
  if any(isnan(freq.(parameter)(:))) && ...             % when there are any NaNs,
      all(cellfun(@isempty,regexp(listing(fn).name, ...   % and the filename
      {'CS\+12ofConditioning\w*200\w*\.mat', ...      % doesn't match either of
      'CS\+12ofConditioning\w*338\w*\.mat'}, 'once')))  % these known exceptions
    warning('NaNs in converted (parameter)')
    figure; plotFTmatrix_TEM(struct('zlim','zeromax'),freq)
    keyboard  % pause to verify
  end
  
  %% replace acq (parameter) time/freq bins including shock artifact w/ NaNs
  
  if ~isempty(regexp(listing(fn).name,'CS\+1[1-7]ofConditioning\w*\.mat','once'))
    for f = 1:numel(freq.freq)
      badt = freq.time > 29.5 - wavlen(f)/2 & ...
        freq.time < 30 + wavlen(f)/2;   % so no time bins will include shock time
      freq.(parameter)(:,f,badt) = NaN;
    end
  end
  % figure; plotFTmatrix_TEM(struct('zlim','zeromax'),freq)
  
  %% detect frequency ridges
  
  cfg = [];
  cfg.parameter = parameter;
  stat = powridges_TEM(cfg,freq);
  t30 = find(stat.time - stat.time(1) > 30,1,'first');
  parameter = {'fridge','rpow','rprom','rtun'};
  for ch = 1:numel(stat.label)
    paramchmat = [squeeze(stat.(parameter{1})(1,ch,:)), squeeze(stat.(parameter{2})(1,ch,:)), squeeze(stat.(parameter{3})(1,ch,:)), squeeze(stat.(parameter{4})(1,ch,:))];
    [R,P] = corrcoef(paramchmat);
    fig = figure(ch); clf; fig.WindowStyle = 'docked'; 
    subplot(numel(parameter)+1,2,1:2:numel(parameter)*2);
    [S,AX,BigAx,H,HAx] = plotmatrix(paramchmat);
    for param = 1:numel(parameter)
      AX(1,param).Title.String = parameter{param};
      AX(param,1).YLabel.String = parameter{param};
      for p2 = find(P(param,:) < 0.025/(numel(stat.label)*numel(P))) % two-tailed w/ Bonferroni correction for multiple comparisons
        AX(param,p2); 
        legend(S(param,p2),['R = ' num2str(R(param,p2),2)], 'Location','North');
      end
      H(param).NumBins = 15;
      subplot(numel(parameter)+1,2,param*2); 
      autocorr(paramchmat(:,param),t30); axis tight
      acax = gca;
      acax.XTick = linspace(0,t30,7);
      acax.XTickLabel = 0:5:30;
      acax.YLabel = [];
    end
    subplot(numel(parameter)+1,2,numel(parameter)*2+1:(numel(parameter)+1)*2);
    imagesc(10.*log10(abs(squeeze(freq.(cfg.parameter)(ch,:,:))).^2));
    colormap(jet); axis xy;
    spcax = gca;
    spcax.YTick = nearest(freq.freq,2.^(0:nextpow2(freq.freq(end))-1))
  end
  outputfile = strrep(inputfile,[filesep spectype filesep],...
    [filesep 'fRidge' filesep]);   % change folder and filename
  outputfile = strrep(outputfile,'.mat',['_' spectype '_fRidge.mat']);
  if existfile_TEM(outputfile)
    warning(['outputfile already exists: ' outputfile(numel(datafolder):end)])
    keyboard  % check before overwriting
  end
  
  %% save tfRidge file
  
  disp(['saving stat to ' outputfile(numel(datafolder):end)])
  save(outputfile,'stat');
  
  %% clear freq to conserve memory
  
  clearvars freq stat
  
  %% update estimate of time to complete analysis
  
  comptime(fn) = toc(starttime);
  esttime = nanmean([esttime; comptime(fn)]); % average into estimate of how long each file should take
end

%% clean-up

output = comptime;
close(wb);

end
