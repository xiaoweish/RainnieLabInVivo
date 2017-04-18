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

chclrs = jet(16)*0.9;

%% load stats

if ~wait4server_TEM(datafolder)
  error('Server connection lost')
end
load(outputagg)     % ridgeT table
tallridge = tall(ridgeT);
clearvars ridgeT

load(outputstats)   % posthoc structure

%% get descriptive stats

% tic
% statarray = grpstats(tallridge,{'rat','channel','block','reltime'}, ...
%   {'all-stats'}, 'DataVars',{'fridge','rprom'})
% toc
% % statarray =
% %   8,132×34 tall table
% %           GroupLabel          rat    channel    block    reltime    GroupCount    numel_fridge    count_fridge    nnz_fridge    min_fridge    max_fridge    range_fridge    mean_fridge     meanci_fridge         predci_fridge        std_fridge    var_fridge    skewness_fridge    kurtosis_fridge    sem_fridge    numel_rprom    count_rprom    nnz_rprom    min_rprom    max_rprom    range_rprom    mean_rprom       meanci_rprom          predci_rprom       std_rprom    var_rprom    skewness_rprom    kurtosis_rprom    sem_rprom
% % Elapsed time is 310.403268 seconds.
% any(statarray.GroupCount ~= statarray.nnz_fridge)
% % ans =
% %   tall logical
% %    0

waitbar(0,wb, 'calculating descriptive statistics - may take up to 5 minutes')
tic
statarray = grpstats(tallridge,{'rat','channel','block','reltime'}, ...
  {'mean','std','kurtosis'}, 'DataVars',{'fridge','rprom'}) %#ok<NOPTS> output variable not created when terminated with ; !?
toc   % Elapsed time is 253.040767 seconds.

%% view distribution of group means to decide which groups to focus on

fig = figure(size(ratT,1)+numel(allchs)+1); clf; fig.WindowStyle = 'docked';
boxplot(gather(statarray.mean_rprom), ...
  {gather(statarray.block),gather(statarray.reltime)}, ...
  'Colors','brg', 'Jitter',1, 'Notch','on', 'PlotStyle','compact', 'Whisker',0.1)
% best comparisons across all rats & channels:  
% Hab3 vs. Acq2 During (grp #8 & 14, comp #293)
% Rcl1 Before vs. During (grp #16 & 17, comp #556)
grps = [8, 14, 16:17];  colors = {'g','m','b','r'};
comps = [293, 556];   cmpname = {'During_Hab3_vs_Acq2','Before_vs_During_Rcl1'};
blks = [3, 5, 6, 6];    % to visualize progression over time w/in whole trials
relts = [2, 2, 1, 2];   % to mark specific times of interest for each
labels = join([intervals(relts), blknames(blks)']);

%% full loop

for r = setdiff(find(~ratT.excluded)',skiprats)
  ratstats = sortrows(gather(statarray(statarray.rat == ratT.ratnums(r),:)), ...
    {'channel','block','reltime'});
  
%% plot summary for this rat

fig = figure(r); clf; fig.WindowStyle = 'docked';

kedges = linspace(floor(min(ratstats.kurtosis_rprom)),...
  ceil(max(ratstats.kurtosis_rprom)),10);

for ch = 1:numel(allchs)
  subplot(2,2,1:2);
  plot(ratstats.mean_rprom(ratstats.channel == allchs{ch}),'Color',chclrs(ch,:))
  hold all
  subplot(2,2,3); 
  histogram(ratstats.kurtosis_rprom(ratstats.channel == allchs{ch}),kedges,...
    'FaceColor',chclrs(ch,:))
  hold all
end

subplot(2,2,1:2); xticks(2:3:(numel(blknames)*numel(intervals))); 
xticklabels(blknames); xtickangle(45); ylabel('Ridge Prominence');
legend(allchs,'Location','EastOutside')

subplot(2,2,3); 
xlabel('Kurtosis of Ridge Prominence'); ylabel('Count');

subplot(2,2,4); 
gscatter(ratstats.mean_fridge, ratstats.mean_rprom, ...
  {ratstats.channel},chclrs); xlabel('Ridge Freq (Hz)'); ylabel('Ridge Prom');
legend('Location','EastOutside')

%% find p-values for main & interaction effects and effect sizes for posthoc comparisons
% effect size (ES) = (mean(high fear) - mean(low fear)) / std(low fear)

% don't bother aggregating across rats, since the selection needs to be made
% among each rat's channels

rpromT = table(repmat(ratT.ratnums(r),size(allchs)), allchs, ...
  nan(size(allchs)), nan(size(allchs)), nan(size(allchs)), ...
  nan(size(allchs)), nan(size(allchs)), nan(size(allchs)), ...
  nan(size(allchs)), nan(size(allchs)), ...
  'VariableNames',{'rat','channel',posthoc.rprom.anovaT{1,1}{2:3,1}, ...
  'Interaction', 'p_During_Hab3_vs_Acq2', 'ES_During_Hab3_vs_Acq2', ...
  'p_Before_vs_During_Rcl1', 'ES_Before_vs_During_Rcl1', 'MaxKurtosis'});

for ch = 1:numel(allchs)
  chstats = ratstats(ratstats.channel == allchs{ch},:);   % so row #s == grps
  ES = [(chstats.mean_rprom(grps(2)) - chstats.mean_rprom(grps(1))) / ...
    chstats.std_rprom(grps(1)), ...
    (chstats.mean_rprom(grps(4)) - chstats.mean_rprom(grps(3))) / ...
    chstats.std_rprom(grps(3))];
  rpromT(ch,3:end) = {posthoc.rprom.anovaT{ch,r}{2:4,7}, ... % 3 ANOVA p-values
    posthoc.rprom.pvals(comps(1),ch,r), ES(1), ...
    posthoc.rprom.pvals(comps(2),ch,r), ES(2), max(chstats.kurtosis_rprom)};
end

% %% visualize largest differences per channel
% 
% for ch = 1:numel(allchs)
%   fig = figure(size(ratT,1)+ch); clf; fig.WindowStyle = 'docked';
% 
%   rchT = gather(tallridge(tallridge.rat == ratT.ratnums(r) & tallridge.channel == allchs{ch} & ...
%     ismember(tallridge.block,blknames(blks)),:));
%   for tr = unique(rchT.trial)'
%     % plot whole trials as black lines
%     trI = find(rchT.trial == tr);
%     plot3(rchT.fridge(trI),rchT.rprom(trI),rchT.time(trI),'k:'); 
%     hold all
%   end
%   
%   view(2); h = cell(size(grps));
%   
%   for g = 1:numel(grps)
%     % plot each grp as color-coded circles
%     trI = find(rchT.block == blknames{blks(g)} & ...
%       rchT.reltime == intervals{relts(g)});
%     h{g} = scatter3(rchT.fridge(trI),rchT.rprom(trI),rchT.time(trI),36,colors{g}, ...
%       'DisplayName',[intervals{relts(g)} ' ' blknames{blks(g)}]);
%   end
%   
%   zlabel('Time from Tone Onset (s)'); xlabel('Ridge Frequency (Hz)')
%   ylabel('Ridge Prominence (ridge/total power)')
%   title(['ANOVA interaction effect p < 10^{-' num2str(floor(-log10(rpromT.Interaction(ch)))) ...
%     '}, posthoc p''s < 10^{-' num2str(floor(-log10(posthoc.rprom.pvals(comps,ch,r)'))) '}'])
%   legend([h{:}],posthoc.gnames(grps),'Location','Best');
%   
%   print([figurefolder num2str(ratT.ratnums(r)) allchs{ch} spectype ...
%             num2str(winlen) 's_fridge_vs_rprom'],'-dpng')
% end
% 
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
