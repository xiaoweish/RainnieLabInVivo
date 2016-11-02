%% Calculate raw spectrograms and coherograms for each channel & trial

info_diff4fear            % load all background info & final parameters

%% full loop

for r = 1:size(ratT,1)
  %% find available spectrogram files
    foldername = [datafolder num2str(ratT.ratnums(r))];
    filelist = what(foldername);
    fileT = table('filename',filelist.mat, 'stimtype',cell(size(filelist.mat)), ...
      'tonenum',cell(size(filelist.mat)), 'phase',cell(size(filelist.mat)), ...
      'ratnum',cell(size(filelist.mat)), 'channel',cell(size(filelist.mat)));
    %% loop through all files
  for k = 1:size(fileT,1)
    fileT.stimtype(k,:) = strncmp(filelist.mat{k}, stimuli, min(cellfun(@numel,stimuli)));  % strfind might be easier
    end
    for ch = 1:numel(allchs)
    [datafolder num2str(ratT.ratnums(r)) filesep ...
        stimuli{s} num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) ...
        allchs{ch} 'Spectrogram.mat'];
      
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
          newpowspctrm(1, f, t) = mean(10*log10(freq.powspctrm(1, f, ...
            abs(freq.time - smtoi(t)) < tshift)), 'omitnan');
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
