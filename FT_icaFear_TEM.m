%% perform ICA decomposition of old fear data & assess results

info_fear                   % load all background info (filenames, etc)

foi = 2.^(0:(1/4):7);   % 1/4-powers of 2 from 1-128 Hz
tapsmofrq = diff(foi);  % smooth each band by diff from next higher
foi = foi(1:end-1);     % trim highest freq to have same numel as tapsmofrq
for f = find(tapsmofrq < 1/3)   % don't care about narrower bands than this
  tapsmofrq(f) = 1/3;           % keeps time windows under 6 seconds
end
t_ftimwin = 2./tapsmofrq;       % for 3 tapers (K=3), T=2/W

%% full loop

for r = 1:size(ratT,1)
  %% define input & output filenames
  
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder 'RawLFPTrialData_' int2str(ratT.ratnums(r)) ...
    'Merged.mat'];
  
  if exist(inputfile,'file')
    % initial ICA components
    outputfile{1} = [datafolder 'ICAcomp_' int2str(ratT.ratnums(r)) ...
      'Merged.mat'];
    
    if exist(outputfile{1},'file')
      disp(['loading ICA components from file: ' outputfile{1}])
      load(outputfile{1})
    else
      %% perform ica decomposition
      
      cfg = [];
      
      cfg.inputfile   = inputfile;
      cfg.outputfile  = outputfile{1};
      
      [comp] = ft_componentanalysis(cfg);
    end
    
    %% visualize results (spatial topography)
    
    fig1 = figure(1); clf;
    cfg = [];
    cfg.component = 1:numel(comp.label);
    cfg.layout    = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
    cfg.colormap  = jet;
    cfg.zlim      = 'maxabs';
    cfg.comment   = 'no';
    
    ft_topoplotIC(cfg, comp)
    fig1.WindowStyle = 'docked';
    print(fig1,[figurefolder int2str(ratT.ratnums(r)) ...
      'Merged_topoplotIC'],'-dpng','-r300')
    
    %% visualize results (over time)
    
    %     cfg.zlim      = 'maxabs';
    %     cfg.viewmode  = 'component';
    %     cfg = ft_databrowser(cfg, comp);
    %
    %     keyboard  % save visual artifacts, if necessary
    %
    %% calculate spectrograms
    
    % spectrograms of ICA components
    outputfile{2} = [datafolder 'ICAcomp_Spectrograms_' ...
      int2str(ratT.ratnums(r)) 'Merged.mat'];
    
    if exist(outputfile{2},'file')
      disp(['loading spectrograms from file: ' outputfile{2}])
      load(outputfile{2})
    else
      cfg             = [];
      
      cfg.method      = 'mtmconvol';
      cfg.output      = 'pow';
      cfg.keeptrials  = 'yes';
      cfg.trials      = 'all';
      
      cfg.foi         = foi;
      cfg.tapsmofrq   = tapsmofrq;
      cfg.t_ftimwin   = t_ftimwin;
      cfg.toi         = '50%'; 	% overlap between smallest time windows
      cfg.pad = 'nextpow2';  % max # samples, rounded up to next power of 2
      
      cfg.outputfile  = outputfile{2};
      
      freq = ft_freqanalysis(cfg,comp);
    end
    
    [ntrl, ncomp, nf, nt] = size(freq.powspctrm);
    
    %     %% restructure time (concatenate all trials into one)
    %
    %     newtrialinfo = [freq.trialinfo zeros(ntrl,2)];
    %     newpowspctrm = zeros(ncomp,nf,0);
    %
    %     for trl = 1:ntrl
    %       tt = ~isnan(squeeze(freq.powspctrm(trl,1,1,:)));  % times in trial
    %       trltime = freq.time(tt);
    %       newtrialinfo(trl,end-1) = length(newpowspctrm) + 1;  % starting index of trl
    %       newtrialinfo(trl,end) = newtrialinfo(trl,end-1) + ...
    %         find(trltime < 0,1,'last');  % starting index of tone
    %       newpowspctrm = cat(3, newpowspctrm, ...
    %         squeeze(freq.powspctrm(trl,:,:,tt)));
    %     end
    %
    %     if any(isnan(newpowspctrm(:))) || any(newtrialinfo(:) == 0)
    %       error('something went wrong')
    %     else
    %       freq.dimord = 'chan_freq_time';
    %       freq.time = 1:length(newpowspctrm);
    %       freq.trialinfo = newtrialinfo;
    %       freq.powspctrm = newpowspctrm;
    %     end
    
    %% average max(t_ftimwin) chunks for easier visualization
    
    tshift = max(t_ftimwin)/2;  % shift time windows by tshift
    newtime = -60:tshift:90;  % average powspctrm within +/- tshift of each
    newpowspctrm = nan(ntrl, ncomp, nf, numel(newtime));
    
    for trl = 1:ntrl
      for ch = 1:ncomp
        for f = 1:nf
          for t = 1:numel(newtime)
            newpowspctrm(trl, ch, f, t) = mean(freq.powspctrm(...
              trl, ch, f, abs(freq.time - newtime(t)) < tshift), ...
              'omitnan');
          end
        end
      end
    end
    
    freq.time = newtime;
    freq.powspctrm = newpowspctrm;
    
    %% visualize results (by frequency)
    
    nw = ceil(sqrt(ntrl));  % # of plots wide
    nh = ceil(ntrl/nw);     % # of plots high
    
    cfg                 = [];
    cfg.parameter       = 'powspctrm';
    cfg.ylim            = [foi(1)-tapsmofrq(1) foi(end)+tapsmofrq(end)];
    cfg.colormap        = jet;
    cfg.fontsize        = 6;
    
    for ch = 1:numel(freq.label)
      %% plot spectrogram
      
      % take maxpow from 95th percentile of timepoints within trial #19
      % (the 2nd recall tone) to catch strongest fear expression but least
      % artifacts
      maxpow = prctile(max(freq.powspctrm(19, ch, :, :)), 95);
      
      cfg.channel         = freq.label{ch};
      cfg.zlim            = [0 maxpow];
      
      fig = figure(ch+1); clf
      
      for trl = 1:ntrl
        cfg.trials        = trl;
        
        subplot(nw,nh,trl); cla
        
        ft_singleplotTFR(cfg, freq);
        
        ax = gca;
        ax.FontSize = cfg.fontsize;
        
        %       maxpow = max([maxpow ax.CLim]);
        %       ax.CLim = [0 maxpow];
        
        %       ax.XTick = freq.trialinfo(:,end);
        %       ax.XTickLabel = cellstr(num2str(freq.trialinfo(:,1)));
        %       xlabel('Trial #s')
        
        xlabel('Time (s)')
        ylabel('Frequency (Hz)')
        title([freq.label{ch} ' Power, Trial #' num2str(trl)])
      end
      
      fig.WindowStyle = 'docked';
      print(fig,[figurefolder int2str(ratT.ratnums(r)) ...
        freq.label{ch} '_Spectrograms'],'-dpng','-r300')
    end
    
    
    %% reject components
    
    %     cfg.method    = 'summary';
    %
    %     % don't know what this does, but it's supposed to be the default and
    %     % seems to avoid an error!
    %     cfg.viewmode  = 'remove';
    %
    %     comp = ft_rejectvisual(cfg,comp);
    %
    %     keyboard
    %% reject artifactual components?
    
    %       ft_rejectcomponent
    
  end
end
