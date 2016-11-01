%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

allchs = sort([lftchs(:); rtchs(:)]);

%% full loop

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
    trlinfo = trlinfo(~ismember(trlinfo,[0 0 2],'rows'),:);   % remove context
    for tr = 1:size(trlinfo,1)
      %% define & check for outputfile
      
      tn = trlinfo(tr,1);   % tone number within phase & stimulus type
      s = trlinfo(tr,2);    % stimulus type
      p = trlinfo(tr,3);    % phase
      
      outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
        stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
        allchs{ch} 'Spectrogram.mat']; %#ok<PFBNS> each worker needs all
      
      %% stop here to avoid continue
      if exist(outputfile2,'file')
        disp(['Loading freq data for ' stimuli{s} ' #' ...
          num2str(tn) ' of ' phases{p} ', Rat #' ...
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
      
      %% reduce time axis & convert to dB for easier visualization
      
      newpowspctrm = nan(1, numel(freq.freq), numel(smtoi));
      
      for f = 1:numel(foi)
        for t = 1:numel(smtoi)
          newpowspctrm(1, f, t) = 10*log10(mean(freq.powspctrm(1, f, ...
            abs(freq.time - smtoi(t)) < tshift), 'omitnan'));
        end
      end
      
      freq.time = smtoi;
      freq.powspctrm = newpowspctrm;
      
      %     %% save color scales
      %
      %     if tr > 10 && tr < 18   % during shocks
      %       powrange(tr,:) = [min(min(newpowspctrm(1,:,[1:29 33:51]))) ...
      %         max(max(newpowspctrm(1,:,[1:29 33:51])))];
      %     else
      %       powrange(tr,:) = [min(min(newpowspctrm(1,:,:))) ...
      %         max(max(newpowspctrm(1,:,:)))];
      %     end
      
      %% plot spectrogram (maybe change to keep log axis?)
      % can plot_matrix_TEM do that already?
      
      % how about adding z-score normalization, either to pre-tone
      %                 [-30+(tshift+max(t_ftimwin)) 0-(tshift+max(t_ftimwin))]
      % or true baseline (calculated with another run through freq_analysis)?
      % [data1ch.time{1}(1)+(tshift+max(t_ftimwin)) -30-(tshift+max(t_ftimwin))]
      
      cfg                 = [];
      cfg.parameter       = 'powspctrm';
      cfg.colormap        = jet;
      
      fig = figure(tr); clf; fig.WindowStyle = 'docked';
      
      ft_singleplotTFR(cfg, freq);
      
      ax = gca;
      ax.XTick = smtoi(1:5:end);
      xlabel('Time from Tone Onset (s)')
      ylabel('Frequency (Hz)')
      title([stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
        num2str(ratT.ratnums(r)) ', Raw ' allchs{ch} ' Spectrogram'])
      print(fig,[figurefolder stimuli{s} num2str(tn) 'of' phases{p} '_' ...
        num2str(ratT.ratnums(r)) allchs{ch} 'Spectrogram'],'-dpng','-r300');
    end
    
    %   %% normalize scales across trials
    %
    %   powrange = [min(powrange(:,1)) max(powrange(:,2))];
    %   for tr = 1:size(trls,1)
    %     fig = figure(tr+1);
    %     for ch = 1:ncomp
    %       subplot(nw,nh,ch);
    %
    %     end
    %
    %     %% save figure
    %
    %     print(fig,[figurefolder num2str(ratT.ratnums(r)) 'Merged_t' ...
    %       num2str(tr) 'ICA_Spectrograms'],'-dpng','-r300')
  end
end
