%% Calculate raw spectrograms and coherograms for each channel & trial
% will take about 48 hours for all 11 rats, assuming similar parameters

CleanSlate  % provides a clean slate to start working with new data/scripts

info_origfear   % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = true;    % to ignore & overwrite old files

errlog = cell(size(ratT,1),numel(allchs));   % MEs saved w/in tr# cells

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %% loop through all channels
  parfor ch = 1:numel(allchs) % defined in info script
    %% define inputfile
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
      'Clean_z' num2str(zthresh) '_clip' num2str(cthresh) '_' ...
      allchs{ch} 'SubTrialData_' num2str(ratT.ratnums(r)) '.mat'];
    
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ', ' allchs{ch} ...
      ' because ' inputfile ' was not found.'])
    continue
  end
  
    %% load input data
    
    disp(['Loading sub-trial data for rat #' num2str(ratT.ratnums(r))])
      S = load(outputfile1,'data');
      data1ch = S.data;
      S = [];   % use empty set instead of clearvars inside parfor loop
    
    %% loop through all tone trials
    
    trlinfo = unique(data1ch.trialinfo,'rows','stable');
    for tr = 1:size(trlinfo,1)
%       try
      %% define & check for outputfile
      
      tn = trlinfo(tr,1);   % trial number within phase
      s = trlinfo(tr,2);    % stimulus type (1 for CS+ or 0 for none)
      p = trlinfo(tr,3);    % phase
      
      cfg             = [];
      
      if s == 0  % no stimulus, i.e., baseline VI-60
        outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
          phases{p} '_' num2str(ratT.ratnums(r)) allchs{ch} '_z' ...
          num2str(zthresh) '_altSpectrogram.mat']; %#ok<PFBNS> each worker needs all
        cfg.toi 	= wav.BLtoi;
      else
        outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
          stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
          allchs{ch} '_z' num2str(zthresh) '_altSpectrogram.mat']; %#ok<PFBNS> each worker needs all
        cfg.toi   = wav.toi;
      end
      
      %% stop here to avoid continue
      if exist(outputfile,'file')
        disp(['freq analysis already conducted for ' stimuli{s} ' #' ...
          num2str(tn) ' of ' phases{p} ', Rat #' ...
          num2str(ratT.ratnums(r)) ', ' allchs{ch} '. Skipping.'])
        continue
      end
      
      %% calculate spectrogram
      
      cfg.method      = 'mtmconvol';
      cfg.output      = 'pow';
      cfg.keeptrials  = 'no';
      cfg.foi         = wav.foi;        % foi;
      cfg.tapsmofrq   = wav.tapsmofrq;  % tapsmofrq;
      cfg.t_ftimwin   = wav.t_ftimwin;  % t_ftimwin;
      cfg.pad         = wav.pad;        % 'nextpow2';
      cfg.outputfile  = outputfile;
      cfg.trials = find(ismember(data1ch.trialinfo,trlinfo(tr,:),'rows'));
      
      freq = ft_freqanalysis(cfg,data1ch);
%       catch ME
%         warning(ME.message);
%         errlog{r,ch}{tr} = ME;
%       end
    end
  end
end
