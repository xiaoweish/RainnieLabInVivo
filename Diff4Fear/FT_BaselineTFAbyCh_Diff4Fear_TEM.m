%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

allchs = sort([lftchs(:); rtchs(:)]);

%% full loop

for r = 1:size(ratT,1)
  %% loop through all channels
  parfor ch = 1:numel(allchs)
    %% define & check for outputfile 
    % keeping this step in here in case baseline is run before other TFA
    
    % could easily merge into main TFA script 
    outputfile1 = [datafolder num2str(ratT.ratnums(r)) filesep 'Clean' ...
      allchs{ch} 'SubTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
    
    %% stop here to avoid continue
    if exist(outputfile1,'file')
      disp(['Loading sub-trial data for rat #' num2str(ratT.ratnums(r)) ...
        ', ' allchs{ch}])
      S = load(outputfile1,'data');
      data1ch = S.data;
      S = [];   % use empty set instead of clearvars inside parfor loop
    else
      %% load single channel file w/ NaNs for artifacts
      
      inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Clean' ...
        allchs{ch} 'TrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
      
      %% stop here to avoid continue
      if ~exist(inputfile,'file')
        warning(['Skipping ' num2str(ratT.ratnums(r)) ' ' allchs{ch} ...
          ' - inputfile not found:  ' inputfile]);
        continue
      end
      
      %% load single channel file w/ NaNs
      disp(['Loading single channel data for rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}])
      S = load(inputfile,'data');
      data1ch = S.data;
      S = [];
      
      %% mark NaNs as artifacts
      
      nanarts = [];
      
      for tr = 1:numel(data1ch.trial)   % keep all trials at this step to avoid having to save this file in different forms
        % identify whether there are any NaNs at each timepoint
        tnan = any(isnan(data1ch.trial{tr}),1);   % that 1 is important in the single channel case!
        
        if any(tnan)
          % determine the file sample #s for this trial
          trsamp = data1ch.sampleinfo(tr,1):data1ch.sampleinfo(tr,2);
          
          while any(tnan)
            % start from the end so sample #s don't shift
            endnan = find(tnan,1,'last');
            tnan = tnan(1:endnan);  % remove any non-NaNs after this
            
            % find last non-NaN before the NaNs
            beforenan = find(~tnan,1,'last');
            
            if isempty(beforenan)   % if no more non-NaNs
              begnan = 1;
              tnan = false;   % while loop ends
            else  % still more to remove - while loop continues
              begnan = beforenan + 1;
              tnan = tnan(1:beforenan);  % remove the identified NaNs
            end
            
            % identify file sample #s that correspond to beginning
            % and end of this chunk of NaNs and append to
            % nanarts
            nanarts = [nanarts; trsamp(begnan) trsamp(endnan)];
          end   % while any(tnan)
        end   % if any(tnan)
      end   % for tr = 1:numel(data1ch.trial)
      
      %% remove NaNs from data & save subtrial data file
      
      cfg                         = [];
      cfg.artfctdef.nan.artifact  = nanarts;
      cfg.artfctdef.reject        = 'partial';
      cfg.outputfile              = outputfile1;
      
      data1ch = ft_rejectartifact(cfg,data1ch);
    end
    
    %% define & check for outputfile
    
    outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
      'BaselineSpectrogram' num2str(ratT.ratnums(r)) allchs{ch} '.mat'];
    
    %% stop here to avoid continue
    if exist(outputfile2,'file')
      warning(['Baseline analysis already conducted for Rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch} '. Skipping.'])
      continue
    end
    
    %% calculate spectrogram
    
    cfg             = [];
    
    cfg.method      = 'mtmconvol';
    cfg.output      = 'pow';
    cfg.keeptrials  = 'no';
    cfg.foi         = foi;
    cfg.tapsmofrq   = tapsmofrq;
    cfg.t_ftimwin   = t_ftimwin;
    cfg.toi         = '50%';
    cfg.pad         = 'nextpow2';
    cfg.outputfile  = outputfile2;
    cfg.trials      = find(ismember(data1ch.trialinfo, ...
      data1ch.trialinfo(1,:), 'rows') & data1ch.time{:}(1) < -30);
    
    freq = ft_freqanalysis(cfg,data1ch);
  end
end
