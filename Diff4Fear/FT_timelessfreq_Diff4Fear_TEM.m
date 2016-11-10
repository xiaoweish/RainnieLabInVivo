%% Calculate raw spectrograms and coherograms for each channel & trial
% will take about 48 hours for all 11 rats, assuming similar parameters

CleanSlate  % provides a clean slate to start working with new data/scripts

info_diff4fear            % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold

errlog = cell(size(ratT,1),numel(allchs));   % this is the only way that works with parfor

%% full loop

for r = 1:size(ratT,1)
  %% loop through all channels
  parfor ch = 1:numel(allchs)
    %% define & check for inputfile
    inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
      'Clean_z' num2str(zthresh) '_' allchs{ch} 'SubTrialData_' ...
      num2str(ratT.ratnums(r)) 'Merged.mat'];
    
    %% stop here to avoid continue
    if ~exist(inputfile,'file')
      errlog{r,ch}{1} = ['clean sub-trial data file not found: ' inputfile];
      warning(errlog{r,ch}{1})
      continue
    end
    
    %% load inputfile
      disp(['Loading sub-trial data for rat #' num2str(ratT.ratnums(r)) ...
        ', ' allchs{ch}])
      S = load(inputfile,'data');
      data1ch = S.data;
      S = [];   % use empty set instead of clearvars inside parfor loop
    
    
    %% loop through all tone trials
    trlinfo = unique(data1ch.trialinfo,'rows','stable');
    for tr = 1:size(trlinfo,1)
      try
        %% define & check for outputfile
        
        tn = trlinfo(tr,1);   % tone number within phase & stimulus type
        s = trlinfo(tr,2);    % stimulus type
        p = trlinfo(tr,3);    % phase
        
        cfg             = [];
        
        if tn == 0 || s == 0  % context extinction or baseline VI-60
          outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
            phases{p} '_' num2str(ratT.ratnums(r)) allchs{ch} '_z' ...
            num2str(zthresh) '_coarsewavSpectrogram.mat']; %#ok<PFBNS> each worker needs all
          cfg.toi 	= coarsewav.BLtoi;  % toi;
        else
          outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
            stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
            allchs{ch} '_z' num2str(zthresh) '_coarsewavSpectrogram.mat']; %#ok<PFBNS> each worker needs all
          cfg.toi   = coarsewav.toi;    % toi;
        end
        
        %% stop here to avoid continue
        if exist(outputfile2,'file')
          disp(['freq analysis already conducted for ' stimuli{s} ' #' ...
            num2str(tn) ' of ' phases{p} ', Rat #' ...
            num2str(ratT.ratnums(r)) ', ' allchs{ch} '. Skipping.'])
          continue
        end
        
        %% calculate spectrogram
        
        cfg.method      = 'wavelet';
        cfg.output      = 'pow';
        cfg.keeptrials  = 'no';
        cfg.pad   = max(pad, ...  % nextpow2 max trial length, or at least 90s
          2^nextpow2(max(cellfun(@range,data1ch.time))*data1ch.fsample)...
          /data1ch.fsample);
        cfg.foi         = coarsewav.foi;
        cfg.width       = coarsewav.width;
        cfg.gwidth      = coarsewav.gwidth;
        cfg.outputfile  = outputfile2;
        cfg.trials = find(ismember(data1ch.trialinfo,trlinfo(tr,:),'rows'));
        
        freq = ft_freqanalysis(cfg,data1ch);
      catch ME
        warning(ME.message);
        errlog{r,ch}{tr} = ME;
      end
    end
  end
end
