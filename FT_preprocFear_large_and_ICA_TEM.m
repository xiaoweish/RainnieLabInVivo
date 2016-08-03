%% Remove artifacts via NEW METHOD:
% 1) remove times containing large and/or clipping artifacts
% 2) remove ICA components whose variance shifts dramatically between
% recordings and/or whose variance remains low except during artifacts

info_fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder 'RawLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % merged LFPs with large & clipping artifacts removed
  outputfile{1} = [datafolder 'LFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % ICA on merged LFPs with large & clipping artifacts removed
  outputfile{2} = [datafolder 'LFPTrialDataICA_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % remixed merged LFPs with bad components removed
  outputfile{3} = [datafolder 'CleanLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
%   if ~exist(outputfile{3},'file')
%     if ~exist(outputfile{2},'file')
%       if ~exist(outputfile{1},'file')
        if ~exist(inputfile,'file')
          error([inputfile ' not found. Run FT_preproc...merge_TEM.m first.'])
        else
          load(inputfile);
        end
        %% remove large artifacts
        
        % define large artifacts
        cfg                               = [];
        cfg.artfctdef.zvalue.channel      = 'AD*';
        cfg.artfctdef.zvalue.cutoff       = 55;
        cfg.artfctdef.zvalue.trlpadding   = 0;
        cfg.artfctdef.zvalue.fltpadding   = 0;
        cfg.artfctdef.zvalue.artpadding   = 0.6;
        cfg.artfctdef.zvalue.rectify      = 'yes';
        cfg.artfctdef.zvalue.interactive  = 'yes';
        
        [~, artifact.large] = ft_artifact_zvalue(cfg,data);
        
        % preview artifacts
        cfg                               = [];
        cfg.artfctdef.large.artifact      = artifact.large;
        
        cfg = ft_databrowser(cfg,data);
        artifact.visual = cfg.artfctdef.visual.artifact;
        
        % remove artifacts from data
        cfg.artfctdef.reject        = 'partial';
        cfg.artfctdef.minaccepttim  = 0.25;
        cfg.outputfile              = outputfile{1};
        
        data = ft_rejectartifact(cfg,data);
%       else
%         disp(['loading LFPs from file: ' outputfile{1}])
%         load(outputfile{1})
%       end
      %% perform ica decomposition
      
      cfg = [];
      cfg.outputfile  = outputfile{2};
      
      comp = ft_componentanalysis(cfg,data);
      
%     else
%       disp(['loading ICA components from file: ' outputfile{2}])
%       load(outputfile{2})
%     end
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
      'Merged_LargeArtsRmvd_topoplotIC'],'-dpng','-r300')
    
    %% visualize results (over time)
    
    cfg.zlim      = 'maxabs';
    cfg.viewmode  = 'component';
    cfg = ft_databrowser(cfg, comp);
    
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
    
    %% average max(t_ftimwin) chunks for easier visualization
    
    tshift = max(t_ftimwin)/2;  % shift time windows by tshift
    newtime = -60:tshift:90;  % average powspctrm within +/- tshift of each
    trls = unique(freq.trialinfo,'rows');
    newpowspctrm = nan(ntrl, ncomp, nf, numel(newtime));
    
    for trl = 1:numel(trls)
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
    
    %% remove bad components & remix LFPs
    
    keyboard
    
%   else
%     disp([outputfile{3} ' already exists. No more preprocessing needed.'])
%   end
  clearvars data comp artifact
end
