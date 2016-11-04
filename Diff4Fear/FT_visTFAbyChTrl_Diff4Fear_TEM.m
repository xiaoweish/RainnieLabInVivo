%% Plots & saves raw or normalized spectrograms for each channel & trial

CleanSlate  % provides a clean slate to start working with new data/scripts
% by clearing all variables, figures, and the command window

info_diff4fear            % load all background info & final parameters



%% full loop

for r = 12:size(ratT,1)
  %% find available spectrogram files
  foldername = [datafolder num2str(ratT.ratnums(r))];
  filelist = what(foldername);
  %% loop through all files
  for k = 1:numel(filelist.mat)
    %% parse filename to ID data
    s = find(strncmp(filelist.mat{k}, stimuli, ...
      min(cellfun(@numel,stimuli))));
    if isempty(s)
      continue
    end
    remain = filelist.mat{k}(numel(stimuli{s})+1:end);
    indx = strfind(remain,'of');
    if isempty(indx)
      continue
    end
    tn = str2double(remain(1:indx-1));
    if isnan(tn)
      continue
    end
    remain = remain(indx+2:end);  % skip '_'
    p = find(strncmp(remain, phases, min(cellfun(@numel,phases))));
    if isempty(p)
      continue
    end
    remain = remain(numel(phases{p})+5:end);  % skip 3-digit ratnum
    ch = find(strncmp(remain, allchs, min(cellfun(@numel,allchs))));
    assert(numel(ch) == 1)
    
    %% if it made it this far, this is a relevant freq file, so load it
    disp(['Loading freq data for ' stimuli{s} ' #' ...
      num2str(tn) ' of ' phases{p} ', Rat #' ...
      num2str(ratT.ratnums(r)) ', ' allchs{ch}])
    S = load([foldername filesep filelist.mat{k}],'freq');
    freq = S.freq;
    S = [];
    
    %% check for altered foi, warn & flag image
    
    if numel(freq.freq) ~= numel(foi)
      warning(['Spectrogram output has ' num2str(numel(freq.freq)) ...
        ' of ' num2str(numel(foi)) ' foi.'])
      maxfdiff = inf;
    else
      maxfdiff = max(abs(freq.freq - foi));
    end
    
    %% reduce time axis & convert to dB for easier visualization
    
    newpowspctrm = nan(1, numel(freq.freq), numel(smtoi));
    
    for f = 1:numel(freq.freq)
      for t = 1:numel(smtoi)
        newpowspctrm(1, f, t) = mean(10*log10(freq.powspctrm(1, f, ...
          abs(freq.time - smtoi(t)) < tshift)), 'omitnan');
      end
    end
    
    if any(all(isnan(newpowspctrm),3))
      continue  % skip this file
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
    
    fig = gcf; clf; fig.WindowStyle = 'docked';
    
    ft_singleplotTFR(cfg, freq);
    
    ax = gca;
    ax.XTick = smtoi(1:5:numel(smtoi));
    xlabel('Time from Tone Onset (s)')
    ylabel('Frequency (Hz)')
    title([stimuli{s} ' #' num2str(tn) ' of ' phases{p} ', Rat #' ...
      num2str(ratT.ratnums(r)) ', Simple ' allchs{ch} ...
      ' Spectrogram, maxfdiff = ' num2str(maxfdiff)])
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
