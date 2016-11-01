%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

%% full loop

allchs = sort([lftchs(:); rtchs(:)]);

for r = 1:size(ratT,1)
  %% loop through all channels
  parfor ch = 1:numel(allchs)
    %% define & check for outputfile
    outputfile1 = [datafolder num2str(ratT.ratnums(r)) filesep 'Clean' ...
      allchs{ch} 'SubTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
    
    %% stop here to avoid continue
    if exist(outputfile1,'file')
      disp(['Loading sub-trial data for rat #' num2str(ratT.ratnums(r))])
      S = load(outputfile1,'data');
      data1ch = S.data;
      clearvars S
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
      disp(['Loading single channel data for rat #' num2str(ratT.ratnums(r))])
      S = load(inputfile,'data');
      data1ch = S.data;
      clearvars S
      
      %% mark NaNs as artifacts
      
      nanarts = [];
      
      for tr = 1:numel(data1ch.trial)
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
    
    %% loop through all tone trials
    trlinfo = unique(data1ch.trialinfo,'rows','stable');
    trlinfo = trlinfo(~ismember(trlinfo,[0 0 2],'rows'),:);
    for tr = 1:size(trlinfo,1)
      %% define & check for outputfile
    outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
        stimuli{trlinfo(tr,2)} num2str(trlinfo(tr,1)) 'of' ...
        phases{trlinfo(tr,3)} '_' num2str(ratT.ratnums(r)) ...
        allchs{ch} 'Spectrogram.mat']; %#ok<PFBNS> each worker needs all
    
    %% stop here to avoid continue
    if exist(outputfile2,'file')
      disp(['Loading freq data for ' stimuli{trlinfo(tr,2)} ' #' ...
        num2str(trlinfo(tr,1)) ' of ' phases{trlinfo(tr,3)} ', Rat #' ...
        num2str(ratT.ratnums(r)) ', ' allchs{ch}])
      S = load(outputfile2,'freq');
      freq = S.freq;
      clearvars S
    else
      %% calculate spectrogram
      
      cfg             = [];
      
      cfg.method      = 'mtmconvol';
      cfg.output      = 'pow';
      cfg.keeptrials  = 'no';
      cfg.foi         = foi;
      cfg.tapsmofrq   = tapsmofrq;
      cfg.t_ftimwin   = t_ftimwin;
      cfg.toi         = toi;
      cfg.pad         = 'nextpow2';
      cfg.outputfile  = outputfile2;
      cfg.trials = find(ismember(data1ch.trialinfo,trlinfo(tr,:),'rows'));
      
      freq = ft_freqanalysis(cfg,data1ch);
    end
    
    %% reduce time axis
    
              %% plot spectrogram (maybe change to keep log axis?)
              % can plot_matrix_TEM do that already?
              
              % how about adding z-score normalization, either to pre-tone
              % or true baseline?
      
              cfg                 = [];
              cfg.baseline        = [-30 0];
              cfg.baselinetype    = 'db';
      
              figure(10*b+s);  clf;
      
              ft_singleplotTFR(cfg, freq);
      
              colormap(jet);
              xlabel('Time from Tone Onset (seconds)');
              ylabel('Frequency (Hz)');
      
              if b == 1
                title(['Spectrogram of 1st ' num2str(t) ' ' stimuli{s} 's of ' ...
                  phases{p} ' for ' num2str(ratT.ratnums(r)) '''s ' allchs{ch}]);
              elseif b == numel(trlblk)
                title(['Spectrogram of Last ' num2str(t) ' ' stimuli{s} 's of ' ...
                  phases{p} ' for ' num2str(ratT.ratnums(r)) '''s ' allchs{ch}]);
              end
      
      %         keyboard; 	% pause to let me decide if this is enough channels
      
              if b == 1
                print([figurefolder '1st' ...
                  num2str(t) stimuli{s} 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
                  allchs{ch} 'Spectrogram'],'-dpng');
              elseif b == numel(trlblk)
                print([figurefolder 'Last' ...
                  num2str(t) stimuli{s} 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
                  allchs{ch} 'Spectrogram'],'-dpng');
              end
            end
    end
  end
end
