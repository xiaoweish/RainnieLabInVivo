function do_mtmfft_OrigFear_TEM( r )
% DO_MTMFFT_ORIGFEAR_TEM conducts timeless frequency analysis by 30s subtrials
%
%
%
%   Depends on global variables defined in info_origfear.
%
% written 6/9/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder ratT fsample stimuli phases 

%% create waitbar

wb = waitbar(0,['Preparing for mtmfft on rat #' num2str(ratT.ratnums(r))]);

%% define analysis parameters

mtmf = get_cfg_TEM('mtmfft', 'OrigFear');
% mtmf = 
%   struct with fields:
% 
%         method: 'mtmfft'
%         output: 'powandcsd'
%     keeptrials: 'yes'
%            pad: 32.7680
%         foilim: [0.7000 300]
%      tapsmofrq: 0.2500

%% Load inputfile

inputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
  'AllClean_shockt_ICA_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];

data = rmvlargefields_TEM(inputfile);     % strip excess historical metadata

assert(~any(any(isnan([data.trial{:}])))) % should have been removed in preproc

if ~isfield(data,'fsample') || isempty(data.fsample)
  data.fsample = fsample;
end

%% define baseline outputfile

outputfile = [datafolder 'mtmfft' filesep num2str(ratT.ratnums(r)) ...
  filesep 'Baseline_shockt_ICA_' num2str(ratT.ratnums(r)) 'mtmfft.mat'];

%% check if it exists

if ~existfile_TEM(outputfile)
  %% separate baseline
  
  cfg = [];
  cfg.trials  = data.trialinfo(:,2) == 0; 	% wherever there's no stimulus
  
  tmpdat = ft_selectdata(cfg, data);
    
  %% break baseline data into 30s sub-trials
  
  cfg = [];
  cfg.length    = 30;
  cfg.overlap   = 0;
  
  tmpdat = ft_redefinetrial(cfg, tmpdat);
  
%   cfg = [];
%   cfg.trials  = 1:20; 	% all rats have at least 87?
%   
%   tmpdat = ft_selectdata(cfg, tmpdat);
  
  %% realign all trials to start at time 0 to avoid overburdening memory
  % otherwise, it pads each trial out to the length of time covered by all the
  % trials together
  
  cfg = [];
  cfg.offset  = [0; -cumsum(diff(tmpdat.sampleinfo(:,1)))];
  
  tmpdat = ft_redefinetrial(cfg, tmpdat);
  
  %% calculate baseline freqanalysis
  
  waitbar(0.1, wb, ...
    ['Calculating baseline mtmfft for rat #' num2str(ratT.ratnums(r))]);
  
  cfg = mtmf;   % default params defined in get_cfg_TEM (recorded above)
  cfg.outputfile  = outputfile;
  
  freq = ft_freqanalysis(cfg, tmpdat);
end

%%% stopped here in edit from do_mtmconvol

%% trim tone-trials to core mtmf.pad time
  
  waitbar(0.5, wb, ...
    ['Preparing tone trials for mtmfft, rat #' num2str(ratT.ratnums(r))]);
  
  cfg = [];
  cfg.trials  = data.trialinfo(:,2) == 1;   % wherever there's a CS+
  
  tmpdat = ft_selectdata(cfg, data);
  
  cfg = [];
  cfg.toilim  = [median(mtmf.toi) - mtmf.pad/2 + 1/data.fsample, ...
    median(mtmf.toi) + mtmf.pad/2 - 1/data.fsample];   % cut 2 samples to avoid rounding errors
  
  tmpdat = ft_redefinetrial(cfg, tmpdat);
  
  %% loop through all tone trials
  
  trlinfo = unique(tmpdat.trialinfo,'rows','stable');
  for tr = 1:size(trlinfo,1)  % trial # across all phases
    %% define trial outputfile
    
    tn = trlinfo(tr,1);   % trial number within phase
    s = trlinfo(tr,2);    % stimulus type (1 for CS+ or 0 for none)
    p = trlinfo(tr,3);    % phase number
    
    outputfile = [datafolder 'mtmfft' filesep num2str(ratT.ratnums(r)) ...
      filesep stimuli{s} num2str(tn) 'of' phases{p} '_shockt_ICA_' ...
      num2str(ratT.ratnums(r)) 'mtmfft.mat'];
    
    %% check if it exists
    %%% left off here in conversion from old script
    
    if ~existfile_TEM(outputfile)
      %% calculate trial spectrogram
      
      waitbar((tr-1)/size(trlinfo,1), wb, ...
        ['Calculating freq for tone trial #' num2str(tr) ', rat #' ...
        num2str(ratT.ratnums(r)) newline 'mean(rattime) = ' ...
        num2str(mean(rattime,'omitnan')/60) ' minutes']);
      
      cfg         = mtmf;
      cfg.trials  = ismember(tmpdat.trialinfo, trlinfo(tr,:), 'rows');
      
      freq = ft_freqanalysis(cfg,tmpdat);
    end
    end