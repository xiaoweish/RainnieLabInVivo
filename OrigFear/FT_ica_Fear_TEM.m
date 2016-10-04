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
r = 8;
% for r = 1:size(ratT,1)
%% define input & output filenames

% merged LFPs with dead channels & clipping artifacts removed
inputfile = [datafolder 'noClipLFPTrialData_' ...
  int2str(ratT.ratnums(r)) 'Merged.mat'];

if exist(inputfile,'file')
  % initial ICA components
  outputfile{1} = [datafolder 'ICAcomp' ...
    int2str(ratT.ratnums(r)) 'Merged_noClip.mat'];
  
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
  
  %% return to original trial structure, padding artifacts with NaNs
  
  [Ntrlinfo, iO] = unique(comp.trialinfo,'rows','stable');
  Ntrl = [NaN(numel(iO),3) Ntrlinfo];
  
  for tone = 1:(numel(iO)-1) % for all but the last trial
    Ntrl(tone,1:3) = [comp.sampleinfo(iO(tone),1) ... % begsample of 1st subtrial
      comp.sampleinfo(iO(tone+1),1)-1 ... % 1 before begsample of next tone-trial
      round(comp.time{iO(tone)}(1)*comp.fsample)]; % offset in samples from tone onset
  end
  Ntrl(end,1:3) = [comp.sampleinfo(iO(end),1) ... % for last tone
    comp.sampleinfo(end,2) ...              % use last subtrial's endsample
    round(comp.time{iO(end)}(1)*comp.fsample)];
  
  cfg           = [];
  cfg.trl       = Ntrl;
    
  comp1 = ft_redefinetrial(cfg, comp);
  
  %% visualize results (over time)
  
  cfg = [];
  cfg.zlim      = 'maxabs';
  cfg.viewmode  = 'component';
%   cfg.channel   = {'runica*'};
  cfg.layout    = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
  
%   % Error in ft_prepare_layout>sens2lay (line 1016)
%   %     [sel1, sel2] = match_str(sens.label, sens.labelorg);
%   % BUG:  everything with org should be changed to old
%   comp1.elec.chanposorg = comp1.elec.chanposold;
%   comp1.elec.labelorg = comp1.elec.labelold;
%   
%   % Stopped in the middle of troubleshooting why the channel list contains
%   % the rejected channels instead of the good channels! They're included
%   % with runica### components in the label list for comp1, so I think the
%   % problem is really in ft_componentanalysis, where it shouldn't be
%   % leaving unused channel names in the label field.  Added breakpoint at
%   % line 197 (first mention of label) to step through and find the problem
%   % next time I run it.  comp1.elec.chantype & chanunit are also wrong.
%   % For now, this will have to do:
%   comp1.elec.chanpos = comp1.elec.chanpos(1:numel(comp1.label),:);
%   comp1.elec.label = comp1.elec.label(1:numel(comp1.label));
%   comp1.elec.tra = comp1.elec.tra(1:numel(comp1.label),:);
% %   load([configfolder 'elec_' MWA '_' ratT.side{r} '.mat']);
% %   comp1.elec.elecpos = elec.elecpos;

  cfg = ft_databrowser(cfg, comp1);
  
  artifact.visual   = cfg.artfctdef.visual.artifact;
  keyboard  % dbcont when satisfied
  
  %% calculate spectrograms
  
  % spectrograms of ICA components
  outputfile{2} = [datafolder 'ICAcomp_Spectrograms_' ...
    int2str(ratT.ratnums(r)) 'Merged_noClip.mat'];
  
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
    print(fig,[figurefolder int2str(ratT.ratnums(r)) 'Merged_noClip' ...
      freq.label{ch} '_Spectrograms'],'-dpng','-r300')
  end
  
  
  %% reject components
  
  cfg.method    = 'summary';
  
  % don't know what this does, but it's supposed to be the default and
  % seems to avoid an error!
  cfg.viewmode  = 'remove';
  
  comp = ft_rejectvisual(cfg,comp);
  
  keyboard
  %% reject artifactual components?
  
  %       ft_rejectcomponent
  
end
% end
