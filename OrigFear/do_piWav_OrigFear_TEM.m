function [output] = do_piWav_OrigFear_TEM( r )
% DO_PIWAV_ORIGFEAR_TEM conducts wavelet TFA by trials on raw data
%
%   Using pi-based frequency & time smoothing parameters as documented below.
%
%   Depends on global variables defined in info_origfear.
%
% written 8/17/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder figurefolder ratT fsample stimuli phases ...
  intervals blkedges blknames mainblocks blksof7names expected regions

%% check inputs

if nargin < 1 || isempty(ratT)
  info_origfear
  r = 1;
end
  
%% create waitbar

wb = waitbar(0,['Preparing for piWav TFA on raw data from rat #' ...
  num2str(ratT.ratnums(r))]);
tic

%% define analysis parameters

piWav = get_cfg_TEM('piWav', 'OrigFear');
% piWav = 
%   struct with fields:
% 
%          width: 7                 % sf = 0.101 - 36.6 Hz, 8.53 @ 59.7Hz
%         gwidth: 3.1416            % st = 0.0044 - 1.58 s
%         method: 'wavelet'
%         output: 'fourier'
%     keeptrials: 'yes'
%            foi: [1×171 double]    % 0.707 - 256 Hz, log spacing
%         wavlen: [1×171 double]    % 0.027 - 9.9 s
%            pad: 131.0720
%            toi: [1×10001 double]  % -60:0.012:60

%% Load inputfile

% Raw LFP data divided into long, non-overlapping tone-triggered trials, merged
% across all recordings for each rat
inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
  'RawLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];

data = rmvlargefields_TEM(inputfile);   % strip excess historical metadata

if ~isfield(data,'fsample') || isempty(data.fsample)
  data.fsample = fsample;
end

data = ft_datatype_raw(data,'hassampleinfo','yes');   % reconstruct if necessary

%% redefine trials to include at least 75s before & after each tone onset
% will allow equal data lengths for activation vs. baseline comparison, assumed
% for later wavSpecRegr stats

% establish current trial definition
if isfield(data.cfg,'trl')
  trl = data.cfg.trl;
else
  trl = [data.sampleinfo round(cellfun(@min,data.time)'*data.fsample) ...
    data.trialinfo];
end

cfg = [];
cfg.trl = trl;
for tr = find(cfg.trl(:,4) ~= 1)'  % skip 1st trial of any recording session
  if cfg.trl(tr,3) > -75*data.fsample
    adjust = cfg.trl(tr,3) + 75*data.fsample;   % # of samples to shift trials by
    cfg.trl(tr-1,2) = cfg.trl(tr-1,2) - adjust;
    cfg.trl(tr,[1 3]) = cfg.trl(tr,[1 3]) - adjust;
  end
end

if ~isequal(cfg.trl,trl)  % if different from current trial definition
  cfg.outputfile = inputfile;   % save back to original filename
  data = ft_redefinetrial(cfg,data);
end

%% define baseline outputfile

comptime = nan(numel(data.trial),1);
esttime = 1589;  % in s, total based on 1st run:  sum(comptime)
% 
% outputfile = [datafolder 'piWav' filesep num2str(ratT.ratnums(r)) ...
%   filesep 'Baseline_raw_' num2str(ratT.ratnums(r)) 'waveletTFAfourier.mat'];
% 
% %% check if it exists
% 
% if ~existfile_TEM(outputfile)
%   %% separate baseline
%   
%   tic
%   waitbar(0, wb, ['Calculating piWav TFA on raw baseline data from rat #' ...
%     num2str(ratT.ratnums(r))]);
%   
%   cfg = [];
%   cfg.trials  = data.trialinfo(:,2) == 0; 	% wherever there's no stimulus
%   
%   tmpdat = ft_selectdata(cfg, data);
%   
%   assert(~any(any(isnan([tmpdat.trial{:}]))))
%   
%   %% break baseline data into 20 sub-trials of length piWav.pad
%   
%   cfg = [];
%   cfg.length    = piWav.pad;
%   cfg.overlap   = 0;
%   
%   tmpdat = ft_redefinetrial(cfg, tmpdat);
%   
%   cfg = [];
%   cfg.trials  = 1:20; 	% all rats have at least 20
%   
%   tmpdat = ft_selectdata(cfg, tmpdat);
%   
%   %% realign all trials to start at time 0 to avoid overburdening memory
%   % otherwise, it pads each trial out to the length of time covered by all the
%   % trials together
%   
%   cfg = [];
%   cfg.offset  = [0; -cumsum(diff(tmpdat.sampleinfo(:,1)))];
%   
%   tmpdat = ft_redefinetrial(cfg, tmpdat);
%   
%   %% calculate baseline freqanalysis
%   
%   cfg = piWav;   % default params defined in get_cfg_TEM, adjust for baseline
%   cfg.toi = ceil((tmpdat.time{1}(1) + piWav.wavlen(1))*fsample)/fsample: ...
%     (piWav.toi(2)-piWav.toi(1)):(tmpdat.time{1}(end) -  piWav.wavlen(1));
%   cfg.keeptrials  = 'yes';
%   cfg.outputfile  = outputfile;
%   
%   freq = ft_freqanalysis(cfg, tmpdat);
%   % figure; ft_multiplotTFR(struct('layout',[configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat']),ft_checkdata(freq,'cmbrepresentation','sparsewithpow'))
%   
%   %% clear memory
%   
%   clearvars freq
%   comptime(end) = toc;
% end

%% trim tone-trials to core piWav.pad time

cfg = [];
cfg.trials  = data.trialinfo(:,2) == 1;   % wherever there's a CS+

tmpdat = ft_selectdata(cfg, data);

cfg = [];
cfg.toilim  = [median(piWav.toi) - piWav.pad/2 + 1/data.fsample, ...
  median(piWav.toi) + piWav.pad/2 - 1/data.fsample];   % cut 2 samples to avoid rounding errors

tmpdat = ft_redefinetrial(cfg, tmpdat);

%% loop through all tone trials

trlinfo = unique(tmpdat.trialinfo,'rows','stable');
for tr = 1:size(trlinfo,1)  % trial # across all phases
  %% define trial outputfile
  
  tn = trlinfo(tr,1);   % trial number within phase
  s = trlinfo(tr,2);    % stimulus type (1 for CS+ or 0 for none)
  p = trlinfo(tr,3);    % phase number
  
  outputfile = [datafolder 'piWav' filesep num2str(ratT.ratnums(r)) ...
    filesep stimuli{s} num2str(tn) 'of' phases{p} '_raw_' ...
    num2str(ratT.ratnums(r)) 'waveletTFAfourier.mat'];
  
  %% check if it exists
  
  if existfile_TEM(outputfile)
    continue  % to next trial
  end

    %% calculate trial spectrogram
    
  tic
  waitbar(sum(comptime,'omitnan')/esttime, ...
    wb, ['Calculating piWav TFA on raw data from tone trial #' num2str(tr) ...
      ', rat #' num2str(ratT.ratnums(r))]);
    
    cfg             = piWav;
    cfg.trials      = ismember(tmpdat.trialinfo, trlinfo(tr,:), 'rows');
    cfg.outputfile  = outputfile;
    
    freq = ft_freqanalysis(cfg,tmpdat);
    
%     if tr > 9 && tr < 26  % plot 16 example tones that likely show fear
%       figure; plotFTmatrix_TEM(struct('dBtransform',true, 'zlim',[30 70], 'layout',[configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat']),ft_checkdata(freq,'cmbrepresentation','sparsewithpow'))
%     end
    
    %% clear memory
    
    clearvars freq
    comptime(tr) = toc;
    esttime = (numel(comptime)+19)*sum(comptime,'omitnan')/(20+tr);

end

%% clean up

output = comptime;
close(wb)

end   % function