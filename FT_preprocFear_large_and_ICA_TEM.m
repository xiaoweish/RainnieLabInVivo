%% Remove artifacts via NEW METHOD:
% 1)  remove channels with more noise than neural signal (extreme variance
%     between motion artifacts and/or account for disproportionate amount
%     of clipping)
% 2)  remove times containing large, jump, and/or clipping artifacts
% 3)  remove ICA components whose variance shifts dramatically between
%     recordings and/or whose variance remains low except during artifacts

info_fear                   % load all background info (filenames, etc)

%% full loop

%% partial loop
minampl = NaN(16,size(ratT,1));
maxdur = NaN(16,size(ratT,1));
totaldur = NaN(16,size(ratT,1));
z = NaN(16,size(ratT,1));
next = 1;   % figure #

%%
for r = 3:size(ratT,1)
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder 'RawLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % merged LFPs with dead channels, large & clipping artifacts removed
  outputfile{1} = [datafolder 'LFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % ICA on merged LFPs with large & clipping artifacts removed
  outputfile{2} = [datafolder 'LFPTrialDataICA_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % remixed merged LFPs with bad components removed
  outputfile{3} = [datafolder 'CleanLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  %   if ~exist(outputfile{3},'file')
  %   if ~exist(outputfile{2},'file')
  %       if ~exist(outputfile{1},'file')
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' int2str(ratT.ratnums(r)) ' because ' ...
      inputfile ' was not found. Run FT_preproc...new_TEM.m first.'])
    continue
  end
  
  %% load input data
  
  load(inputfile);
  
  %   if ratT.finalch(r)
  %     disp('Using previously selected not-dead channels')
  %   else
  %% divide 154s core of each trial into 22s chunks
  % keeping shock artifact separate from tone response
  
  cfg           = [];
  cfg.toilim    = [-60 94];
  data1 = ft_redefinetrial(cfg, data);
  
  cfg           = [];
  cfg.length    = 22;
  cfg.overlap   = 0;
  data1 = ft_redefinetrial(cfg, data1);
  
  %% take 1st derivative of signal
  
  cfg = [];
  cfg.absdiff = 'yes';
  
  d1dat = ft_preprocessing(cfg,data1);
  
  %   %% label shock trials
  %
  %   alltrials = 1:numel(data1.trial);
  %   shocktr = false(size(alltrials));
  %
  %   for tone = 11:17  % in phase 1
  %     trls = find(data1.trialinfo(:,1) == tone & data1.trialinfo(:,2) == 1);
  %     for tr = trls'
  %       if data1.time{tr}(1) == 28
  %         shocktr(tr) = true;
  %       end
  %     end
  %   end
  
  %% set amplthreshold for clipping artifacts
  
  trltime = vertcat(data1.time{:})';  % time x trials
  shocktime = abs(32-trltime) < 2.5; % 29.5-34.5 s  % time x trials
  diff1 = cat(3,d1dat.trial{:});  % channels x time x trials
  [nch, nt, ntrl] = size(diff1);
  diff2 = [diff(diff1,1,2) zeros(nch,1,ntrl)];
  ampl = nan(size(diff2));
  for tp = 25:(nt-25)  % sliding 50 ms time windows
    ampl(:,tp,:) = max(abs(diff2(:,(tp-24):(tp+25),:)),[],2);
  end
  
  fig = figure(next); clf; fig.WindowStyle = 'docked'; hold all;
  next = next + 1;
  for ch = 1:nch
    minampl(ch,r) = min(ampl(ch,~shocktime),[],2,'omitnan');
    histogram(ampl(ch,~shocktime),0:0.4883:20);
  end
  axis('tight');
  title(['Non-Shock Clipping for Rat #' int2str(ratT.ratnums(r))]);
  legend(d1dat.label, 'Location','eastoutside');
  xlabel('diff(diff(Amplitude)) between Samples (Max in 50 ms Window)');
  ylabel('# of Samples (50 ms Sliding Windows)');
  
  %% set timethreshold for clipping artifacts
  
  ident = abs(diff2) <= 3;
  % determine the number of consecutively identical samples
  dur = zeros(size(ident));
  for sgnlop=1:nch
    for trlop = 1:ntrl
      up = find(diff([0 ident(sgnlop,:,trlop)])== 1);
      dw = find(diff([ident(sgnlop,:,trlop) 0])==-1);
      for k=1:length(up)
        dur(sgnlop,up(k):dw(k),trlop) = dw(k)-up(k);
      end
    end
  end
  
  fig = figure(next); clf; fig.WindowStyle = 'docked'; hold all;
  next = next + 1;
  for ch = 1:nch
    maxpertrl = max(dur(ch,~shocktime),[],2,'omitnan');
    maxdur(ch,r) = max(maxpertrl(:));
    sumpertrl = sum(dur(ch,~shocktime) > 50,'omitnan');
    totaldur(ch,r) = sum(sumpertrl(:));
    h = histogram(dur(ch,~shocktime));
    h.Normalization = 'probability';
    h.BinWidth = 25;
  end
  title(['Non-Shock Clipping for Rat #' int2str(ratT.ratnums(r))]);
  xlim([25 25+max(maxdur(:,r))]);
  ylim([0 (25+max(maxdur(:,r)))/sum(~shocktime(:))]);
  legend(d1dat.label, 'Location','eastoutside');
  xlabel('Duration of "Clipping" (Less than 3 uV Diff2) in Samples');
  ylabel('Probability of "Clipping" per Sample');
  
  %% check "clipping" artifacts on worst channel(s)
  %%% revert to just showing the detected artifacts, not the whole trial
  %%% (gets too confusing), then BE DONE WITH IT ALREADY!!!
  
  z(1:nch,r) = (totaldur(1:nch,r) - mean(totaldur(1:nch,r))) / ...
    std(totaldur(1:nch,r));
  badch = find(z(1:nch,r) > 1.5);
  if isempty(badch)
    [~, badch] = max(z(1:nch,r));
  end
  nextfig = next;
  for ch = badch'
    clip = squeeze(dur(ch,:,:) > 50);   % time x trial
    fig = figure(next); clf; fig.WindowStyle = 'docked'; hold all;
    next = next + 1; labels = {};
    for tr = find(any(clip))
      yyaxis left
      plot(trltime(clip(:,tr),tr), data1.trial{tr}(ch,(clip(:,tr))),'.');
      labels{end+1} = ['Trial #' num2str(tr)];
      yyaxis right
      plot(trltime(clip(:,tr),tr), diff2(ch,clip(:,tr),tr),'.');
    end
    axis('tight'); % ylim([-5 5]);
    ylabel('diff(diff(Amplitude)) between Samples (uV)');
    yyaxis left; axis('tight'); ylabel('Raw Data (uV)');
    xlabel('Time from Tone Onset (seconds)'); 
    legend(labels, 'Location','eastoutside');
    title(['Rat #' int2str(ratT.ratnums(r)) ...
      ', Bad Channel: ' d1dat.label{ch}]);
  end
  next = nextfig; % overwrite these figures after...
  keyboard  % pause & check that detected artifacts are really clipping
end
%% stop
keyboard
%     What value is just lower (amplthreshold) or higher (timethreshold) than
%     most of the non-artifactual data? Set both threshold in the section that
%     runs ft_artifact_clip. If any channels stand out from the rest,
%     invalidate them in the next section.

%% reject dead channels based on extreme variance other than shocks:
% 1/var much greater than most channels (cutoff between 2 & 4e-4 per rat)
% or var frequently > var across channels during shock trials
% or unstable across recordings

cfg             = [];
cfg.method      = 'summary';
%   cfg.metric      = '1/var';
%   cfg.trials      = alltrials(~shocktr);
cfg.keeptrial   = 'yes';  % won't invalidate trials marked "bad"

%   cfg.layout  = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
% leave layout out to disable trial plotting because of
% BUG IN rejectvisual_summary>display_trial (line 610)
% http://bugzilla.fieldtriptoolbox.org/show_bug.cgi?id=2978

data1 = ft_rejectvisual(cfg,data1);
% BUG IN rejectvisual_summary>redraw (line 279)
% http://bugzilla.fieldtriptoolbox.org/show_bug.cgi?id=1474

% BUG IN rejectvisual_summary>redraw (line 309)
% http://bugzilla.fieldtriptoolbox.org/show_bug.cgi?id=3005

notdeadchs{r} = data1.label;  %#ok<*SAGROW>

%% if satisfied

clearvars data1
end

%% select good channels in full dataset & start w/ empty artifact struct

cfg           = [];
cfg.channel   = notdeadchs{r};

data = ft_selectdata(cfg,data);

artifact = [];

%% define clipping artifacts

cfg                                 = [];

cfg.artfctdef.clip.channel          = 'AD*';
cfg.artfctdef.clip.pretim           = 0.1;
cfg.artfctdef.clip.psttim           = 0.1;
cfg.artfctdef.clip.timethreshold    = 0.05;   % s
cfg.artfctdef.clip.amplthreshold    = 10;     % uV
%   cfg.artfctdef.clip.blame            = true;

[~, artifact.clip] = ft_artifact_clip(cfg,data);

% bug in ft_artifact_clip adds time after end of file, triggers bug in
% convert_event that breaks ft_databrowser as noted below
endsamp = sum(numel([data.time{:}]));
if artifact.clip(end,end) > endsamp
  artifact.clip(end,end) = endsamp;
end

%% identify large artifacts

% set threshold at twice the height of the largest fear-related delta
% oscillation
cfg                               = [];
cfg.artfctdef.zvalue.channel      = 'AD*';
cfg.artfctdef.zvalue.cutoff       = 16;
cfg.artfctdef.zvalue.trlpadding   = 0;
cfg.artfctdef.zvalue.fltpadding   = 0;
cfg.artfctdef.zvalue.artpadding   = 0.1;

cfg.artfctdef.zvalue.cumulative   = 'no';  % This uses max z-value
% across channels, rather than sum, which can smooth out single-channel
% artifacts, and ones with variable timing on different channels.

cfg.artfctdef.zvalue.rectify      = 'yes';
cfg.artfctdef.zvalue.interactive  = 'yes';
%   cfg.artfctdef.zvalue.interactive  = 'no';

[~, artifact.large] = ft_artifact_zvalue(cfg,data);

%% identify sudden "jumps" in the data

% set threshold at twice the height of the largest fear-related delta
% oscillation
cfg                                 = [];

% channel selection, cutoff and padding
cfg.artfctdef.zvalue.channel        = 'AD*';
cfg.artfctdef.zvalue.cutoff         = 36;
cfg.artfctdef.zvalue.trlpadding     = 0;
cfg.artfctdef.zvalue.artpadding     = 0.1;
cfg.artfctdef.zvalue.fltpadding     = 0;

% algorithmic parameters
cfg.artfctdef.zvalue.cumulative     = 'no';  % uses max z-value across
% channels, rather than sum, which can smooth out single-channel artifacts

cfg.artfctdef.zvalue.medianfilter   = 'yes';
cfg.artfctdef.zvalue.medianfiltord  = 15;  % wide enough not to catch too many short blips
cfg.artfctdef.zvalue.absdiff        = 'yes';

% make the process interactive
cfg.artfctdef.zvalue.interactive    = 'yes';

[~, artifact.jump] = ft_artifact_zvalue(cfg,data);

%% mark any disconnection events as visual artifacts
% If any clipping artifacts in this trial, zoom to Horizontal = 1 second.
% Skip to next clipping artifact and page through it one Segment at a
% time to verify that it's truly clipping.  See if it can be blamed on
% one or two channels that should be invalidated instead.  When you reach
% the end of the artifact, hit the next clipping artifact button again.
% If there are no more in the trial, it won't respond (command window
% reads "no later trialsegment with "clip" artifact found").  Zoom out to
% full trial by setting Horizontal = total # of current trialsegments.
% Skip to next trial with clipping artifacts and repeat.

cfg                               = [];
cfg.artfctdef.clip.artifact       = artifact.clip;
cfg.artfctdef.large.artifact      = artifact.large;
cfg.artfctdef.jump.artifact       = artifact.jump;

% bug in convert_event, lines 180 & 181 should be swapped - prevents
% plotting of all but the first large & jump artifacts
cfg = ft_databrowser(cfg,data);

artifact.visual   = cfg.artfctdef.visual.artifact;
keyboard  % dbcont when satisfied

%% remove artifacts from data

cfg.artfctdef.reject        = 'partial';
cfg.artfctdef.minaccepttim  = 0.25;
cfg.outputfile              = outputfile{1};

data = ft_rejectartifact(cfg,data);
%     else
%       disp(['loading LFPs from file: ' outputfile{1}])
%       load(outputfile{1})
%       end
%     %% perform ica decomposition
%
%     cfg = [];
%     cfg.outputfile  = outputfile{2};
%
%     comp = ft_componentanalysis(cfg,data);
%
%   else
%     disp(['loading ICA components from file: ' outputfile{2}])
%     load(outputfile{2})
%   end
%   %% visualize results (spatial topography)
%
%   fig1 = figure(1); clf;
%   cfg = [];
%   cfg.component = 1:numel(comp.label);
%   cfg.layout    = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
%   cfg.colormap  = jet;
%   cfg.zlim      = 'maxabs';
%   cfg.comment   = 'no';
%
%   ft_topoplotIC(cfg, comp)
%   fig1.WindowStyle = 'docked';
%   print(fig1,[figurefolder int2str(ratT.ratnums(r)) ...
%     'Merged_LargeArtsRmvd_topoplotIC'],'-dpng','-r300')
%
%   %% visualize results (over time)
%
%   cfg.zlim      = 'maxabs';
%   cfg.viewmode  = 'component';
%   cfg = ft_databrowser(cfg, comp);
%
%   %% calculate spectrograms
%
%   % spectrograms of ICA components
%   outputfile{2} = [datafolder 'ICAcomp_Spectrograms_' ...
%     int2str(ratT.ratnums(r)) 'Merged.mat'];
%
%   if exist(outputfile{2},'file')
%     disp(['loading spectrograms from file: ' outputfile{2}])
%     load(outputfile{2})
%   else
%     cfg             = [];
%
%     cfg.method      = 'mtmconvol';
%     cfg.output      = 'pow';
%     cfg.keeptrials  = 'yes';
%     cfg.trials      = 'all';
%
%     cfg.foi         = foi;
%     cfg.tapsmofrq   = tapsmofrq;
%     cfg.t_ftimwin   = t_ftimwin;
%     cfg.toi         = '50%'; 	% overlap between smallest time windows
%     cfg.pad = 'nextpow2';  % max # samples, rounded up to next power of 2
%
%     cfg.outputfile  = outputfile{2};
%
%     freq = ft_freqanalysis(cfg,comp);
%   end
%
%   [ntrl, ncomp, nf, nt] = size(freq.powspctrm);
%
%   %% average max(t_ftimwin) chunks for easier visualization
%
%   tshift = max(t_ftimwin)/2;  % shift time windows by tshift
%   newtime = -60:tshift:90;  % average powspctrm within +/- tshift of each
%   trls = unique(freq.trialinfo,'rows');
%   newpowspctrm = nan(ntrl, ncomp, nf, numel(newtime));
%
%   for trl = 1:numel(trls)
%     for ch = 1:ncomp
%       for f = 1:nf
%         for t = 1:numel(newtime)
%           newpowspctrm(trl, ch, f, t) = mean(freq.powspctrm(...
%             trl, ch, f, abs(freq.time - newtime(t)) < tshift), ...
%             'omitnan');
%         end
%       end
%     end
%   end
%
%   freq.time = newtime;
%   freq.powspctrm = newpowspctrm;
%
%   %% visualize results (by frequency)
%
%   nw = ceil(sqrt(ntrl));  % # of plots wide
%   nh = ceil(ntrl/nw);     % # of plots high
%
%   cfg                 = [];
%   cfg.parameter       = 'powspctrm';
%   cfg.ylim            = [foi(1)-tapsmofrq(1) foi(end)+tapsmofrq(end)];
%   cfg.colormap        = jet;
%   cfg.fontsize        = 6;
%
%   for ch = 1:numel(freq.label)
%     %% plot spectrogram
%
%     % take maxpow from 95th percentile of timepoints within trial #19
%     % (the 2nd recall tone) to catch strongest fear expression but least
%     % artifacts
%     maxpow = prctile(max(freq.powspctrm(19, ch, :, :)), 95);
%
%     cfg.channel         = freq.label{ch};
%     cfg.zlim            = [0 maxpow];
%
%     fig = figure(ch+1); clf
%
%     for trl = 1:ntrl
%       cfg.trials        = trl;
%
%       subplot(nw,nh,trl); cla
%
%       ft_singleplotTFR(cfg, freq);
%
%       ax = gca;
%       ax.FontSize = cfg.fontsize;
%
%       %       maxpow = max([maxpow ax.CLim]);
%       %       ax.CLim = [0 maxpow];
%
%       %       ax.XTick = freq.trialinfo(:,end);
%       %       ax.XTickLabel = cellstr(num2str(freq.trialinfo(:,1)));
%       %       xlabel('Trial #s')
%
%       xlabel('Time (s)')
%       ylabel('Frequency (Hz)')
%       title([freq.label{ch} ' Power, Trial #' num2str(trl)])
%     end
%
%     fig.WindowStyle = 'docked';
%     print(fig,[figurefolder int2str(ratT.ratnums(r)) ...
%       freq.label{ch} '_Spectrograms'],'-dpng','-r300')
%   end
%
%   %% remove bad components & remix LFPs
%
%   keyboard
%
%   %   else
%   %     disp([outputfile{3} ' already exists. No more preprocessing needed.'])
%   %   end
%   clearvars data comp artifact
end