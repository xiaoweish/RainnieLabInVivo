%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

allchs = sort([lftchs(:); rtchs(:)]);

%% full loop

for r = 1:size(ratT,1)
  %% find available spectrogram files
    foldername = [datafolder num2str(ratT.ratnums(r))];
    filelist = what(foldername);
    %% loop through all files
  for k = 1:numel(filelist.mat)   % HAVEN'T UPDATED FORMAT STRING YET - NOT SURE IF THIS IS THE BEST APPROACH ANYWAY
      files(k,:) = sscanf(filelist.mat{k}, '%*s %d %d %*s', [1, inf]);  % strfind might be easier
    end
    for ch = 1:numel(allchs)
    trlinfo = unique(data1ch.trialinfo,'rows','stable');
    trlinfo = trlinfo(~ismember(trlinfo,[0 0 2],'rows'),:);   % remove context
    for tr = 1:size(trlinfo,1)
      %% define & check for outputfile
      
      tn = trlinfo(tr,1);   % tone number within phase & stimulus type
      s = trlinfo(tr,2);    % stimulus type
      p = trlinfo(tr,3);    % phase
      
      outputfile2 = [datafolder num2str(ratT.ratnums(r)) filesep ...
        stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
        allchs{ch} 'Spectrogram.mat'];
      
      %% stop here to avoid continue
      if exist(outputfile2,'file')
        disp(['Loading freq data for ' stimuli{s} ' #' ...
          num2str(tn) ' of ' phases{p} ', Rat #' ...
          num2str(ratT.ratnums(r)) ', ' allchs{ch}])
        S = load(outputfile2,'freq');
        freq = S.freq;
        S = [];
      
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
      
      % how about adding z-score normalization, either to pre-tone:
      % [-30+(tshift+max(t_ftimwin)) 0-(tshift+max(t_ftimwin))]
      % or true baseline (calculated with another run through freq_analysis):
      % [data1ch.time{1}(1)+(tshift+max(t_ftimwin)) -30-(tshift+max(t_ftimwin))]
      
      cfg                 = [];
      cfg.parameter       = 'powspctrm';
      cfg.colormap        = jet;
      
      fig = figure(tr); clf; fig.WindowStyle = 'docked';
      
      ft_singleplotTFR(cfg, freq);
      
      ax = gca;
      ax.XTick = smtoi(1:5:numel(smtoi));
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
