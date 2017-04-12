%% Plots spectrograms in a topographic arrangement

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear   % load all background info & final parameters

spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
winlen        = 2;          % movwin(1) = length of moving windows
redo          = true;       % to ignore & overwrite old files
skiprats      = [];         % already processed or running on another computer

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

outputagg     = [datafolder 'powridges' num2str(winlen) 's_agg.mat'];
outputstats   = [datafolder 'powridges' num2str(winlen) 's_stats.mat'];

%% load stats

if ~wait4server_TEM(datafolder)
  error('Server connection lost')
end
load(outputagg)     % ridgeT table
load(outputstats)   % posthoc structure

%% full loop

for r = setdiff(find(~ratT.excluded)',skiprats)
  
%% find lowest p-values for main & interaction effects and posthoc comparisons
%%% NEED TO SWITCH TO LARGEST DIFFERENCES WITHIN BLOCKS AND WITHIN RELTIMES %%%
% it doesn't mean much when the biggest change is different in both

rpromT = table(nan(size(allchs)),nan(size(allchs)),nan(size(allchs)), ...
  nan(size(allchs)),nan(size(allchs)),nan(size(allchs)), ...
  cell(size(allchs)),cell(size(allchs)), 'VariableNames', ...
  {posthoc.rprom.anovaT{1,1}{2:3,1},'Interaction','MinPosthocP', ...
  'StdDevofMeans','RangeofMeans','LowestMean','HighestMean'},'RowNames',allchs);

for ch = 1:numel(allchs)
  rpromT(ch,1:6) = {posthoc.rprom.anovaT{ch,r}{2:4,7}, ... % 3 ANOVA p-values
    min(posthoc.rprom.pvals(:,ch,r),[],1,'omitnan'), ...  % 1 posthoc p-value
    std(posthoc.rprom.means(:,ch,r),[],1,'omitnan'), ...  % how variable are the group means
    range(posthoc.rprom.means(:,ch,r),1)};  % largest absolute difference in means
  rpromT(ch,7) = posthoc.gnames(posthoc.rprom.means(:,ch,r) == ...
    min(posthoc.rprom.means(:,ch,r),[],1,'omitnan'));
  rpromT(ch,8) = posthoc.gnames(posthoc.rprom.means(:,ch,r) == ...
    max(posthoc.rprom.means(:,ch,r),[],1,'omitnan'));
end

%% visualize largest differences per channel

for ch = 1:numel(allchs)
  fig = figure(ch); clf; fig.WindowStyle = 'docked';
  lowest = strsplit(rpromT.LowestMean{ch},{'=',','});
  highest = strsplit(rpromT.HighestMean{ch},{'=',','});
  
  rchI = ridgeT.rat == ratT.ratnums(r) & ridgeT.channel == allchs{ch} & ...
    (ridgeT.block == lowest{4} | ridgeT.block == highest{4});
  for tr = unique(ridgeT.trial(rchI))'
    % plot whole trials as black lines
    trI = find(rchI & ridgeT.trial == tr);
    h = plot3(ridgeT.time(trI),ridgeT.fridge(trI),ridgeT.rprom(trI),'k'); 
    alpha(h,1/sum(expected));
    hold all
  end
  
  %%% NEED TO FIGURE OUT HOW TO DEFAULT TO YZ VIEW %%%
  
  % plot lowest reltime as blue circles
  trI = find(rchI & ridgeT.(lowest{1}) == lowest{2} & ridgeT.(lowest{3}) == lowest{4});
  scatter3(ridgeT.time(trI),ridgeT.fridge(trI),ridgeT.rprom(trI),36,'b');
  
  % plot highest reltime as red circles
  trI = find(ridgeT.rat == ratT.ratnums(r) & ridgeT.channel == allchs{ch} & ...
    ridgeT.(highest{1}) == highest{2} & ridgeT.(highest{3}) == highest{4});
  scatter3(ridgeT.time(trI),ridgeT.fridge(trI),ridgeT.rprom(trI),36,'r')
  
  xlabel('Time from Tone Onset (s)'); ylabel('Ridge Frequency (Hz)')
  zlabel('Ridge Prominence (fraction of total power)')
  title(['ANOVA interaction effect p = ' num2str(rpromT.Interaction(ch)) ...
    ', min posthoc p = ' num2str(rpromT.MinPosthocP(ch))])
  legend({strjoin(unique([lowest(4) highest(4)]),' & '), ...
    rpromT.LowestMean{ch}, rpromT.HighestMean{ch}}, 'Location','Best');
end

%% plot topographically

cfg = [];
  cfg.layout    = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.colormap  = jet;
  

%% select best channels & plot comparisons

for a = 1:numel(regions)
  
end

%% the rest...

ratfolder = [datafolder num2str(ratT.ratnums(r)) filesep];
  
  cfg = [];
  cfg.layout    = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];
  cfg.zlim      = 'maxabs';
  cfg.colormap  = jet;
          
  %% pre-select interesting examples
  
  ex(1).p = 1;  ex(1).tn = 10;  % habituation
  ex(2).p = 1;  ex(2).tn = 17;  % acquisition
  ex(3).p = 2;  ex(3).tn = 1;   % recall
  ex(4).p = 3;  ex(4).tn = 15;  % extinction
  
  %% loop through, plotting spectrograms
  
  for x = 1:numel(ex)
      %% define trial inputfile
      
      p = ex(x).p; tn = ex(x).tn;
      
      inputfile = [ratfolder normtype 'Norm_' spectype 'TFA_' ...
        stimuli{1} num2str(tn) 'of' phases{p} '_' ...
        num2str(ratT.ratnums(r)) 'allchs.mat'];
      
      %% check if it exists
      
      if ~exist(inputfile,'file')
        errlog{r}{tn,p}.warning = ['Skipping ' stimuli{1} ' ' ...
          num2str(tn) ' of ' phases{p} ' for rat #' ...
          num2str(ratT.ratnums(r)) ' because inputfile ' ...
          inputfile(numel(ratfolder)+1:end) ' does not exist.'];
        warning(errlog{r}{tn,p}.warning)
        continue  % to next example
      end
      
      %% load data
      
      load(inputfile)
      
      %% multiplot (full spectrograms)
      
      figure(10*r+x); clf;
%       subplot(1,3,1); 
      cfg.xlim = [-30 60]; cfg.ylim = [0 120];
      ft_multiplotTFR(cfg,freq)
      
%       % topoplot (delta power during/after tones)
%       
%       subplot(1,3,2);   cfg.xlim = [0 60];  cfg.ylim = [0 6];
%       ft_topoplotTFR(cfg,freq)
%       
%       % topoplot (mid-gamma power during/after tones)
%       
%       subplot(1,3,3);   cfg.xlim = [0 60];  cfg.ylim = [45 60];
%       ft_topoplotTFR(cfg,freq)
      
%% save figure

print([figurefolder normtype 'Norm_' spectype 'TFA_' ...
        stimuli{1} num2str(tn) 'of' phases{p} '_' ...
        num2str(ratT.ratnums(r)) 'topoSpec'],'-dpng');
      
  end % example trial
end % rat

%% save errlog

disp('Analysis complete!  Saving errlog.')
save([datafolder 'errlog' datestr(now,29) ...
  '_FT_topoplotTFA_OrigFear_TEM'], 'errlog')
