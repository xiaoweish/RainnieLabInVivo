function [ output ] = do_RidgeVbehav_OrigFear_TEM( spectype, r, wMult )
% DO_RIDGEVBEHAV_ORIGFEAR_TEM correlates tfRidge data with behavior:
%   1) load tfRidge data specified by input arguments
%   2) align operant data with neural
%       a) # of responses per 30s BDA tone period w/ tfRidge frequency mean &
%           variance in same 30s period
%       b) BSR per tone
%       c) (later) response-triggered average +/- SEM for each tfridge metric
%       d) (later) peristimulus (tone-triggered) time histogram of operant responses &
%           tfridge metrics
%   3) align freezing data with neural
%       a) % freezing per 30s BDA tone period w/ tfRidge frequency mean &
%           variance in same 30s period
%       b) increase in freezing per tone
%   4) run stats correlating neural activity with current behaviors
%   5) run stats correlating neural response during/after one tone with
%       behavioral response to next tone
%
% written 8/23/17 by Teresa E. Madsen, Ph.D.

%% import global metadata structure

global exptMeta

if isempty(exptMeta);   info_origfear;   end

%% check inputs & assign defaults

if nargin == 0  % like when I just hit "Run and Time" in the Editor tab
  spectype  = 'piWav';  % close to FT default wavelet params, but using pi for integer # of cycles, etc.
  r         = 1;        % poster rat
  wMult     = 1.5;      % tfRidge bandwidth multiplier
else
  wMult = wMult{2};
end

%% create waitbar

wb = waitbar(0, ['Preparing to run RidgeVbehav on rat #' ...
  num2str(exptMeta.ratT.ratnums(r))]);

%% prepare_neighbours determines what sensors may form clusters

neighbfile = [exptMeta.configfolder 'neighb_' exptMeta.ratT.MWA{r} '_' ...
  exptMeta.ratT.side{r} '.mat'];

if existfile_TEM(neighbfile)
  load(neighbfile)
else
  cfg = [];
  cfg.method        = 'distance';
  cfg.neighbourdist = 0.5;  % mm
  cfg.elecfile      = [exptMeta.configfolder 'elec_' exptMeta.ratT.MWA{r} ...
    '_' exptMeta.ratT.side{r} '.mat'];
  neighbours        = ft_prepare_neighbours(cfg);
  save(neighbfile,'neighbours')
end
% make sure loaded or calculated version is as expected
if any(cellfun(@numel,{neighbours(:).neighblabel}) < 3) || ...
    any(cellfun(@numel,{neighbours(:).neighblabel}) > 5)
  warning('unexpected # of neighbors')
  cfg = [];
  cfg.neighbours = neighbours;
  cfg.layout = [exptMeta.configfolder 'layout_' exptMeta.ratT.MWA{r} '_' ...
    exptMeta.ratT.side{r} '.mat'];
  ft_neighbourplot(cfg)
  keyboard
end

%% load operant count BDA tones and convert to BSR

BSRfile = [exptMeta.datafolder 'preprocBehav' filesep 'AllRatsBSR.mat'];

if existfile_TEM(BSRfile)
  load(BSRfile);   % BSR
else
  load(strrep(BSRfile,'BSR.mat','BDAtones.mat'));   % cntBDAtones
  
  BSR = cellfun(@(x) (x(:,1) - x(:,2)) ./ (x(:,1) + x(:,2)), ...
    cntBDAtones(~exptMeta.ratT.excluded), 'UniformOutput',false); %#ok<USENS> loaded from file
  BSR = [BSR{:}]';
  % if count is NaN rather than 0, don't change BSR from NaN to 1
  omit = cellfun(@(x) any(isnan(x),2), cntBDAtones(~exptMeta.ratT.excluded), ...
    'UniformOutput',false);
  omit = [omit{:}]';
  % if no operant behavior before or during tone, consider it complete suppression
  BSR(isnan(BSR) & ~omit) = 1;
  % if operant behavior increases in response to tone, consider it no suppression
  BSR(BSR < 0) = 0;
  
  save(BSRfile,'BSR')
end

%% loop through phases
% run each all the way through stat plots, then clear memory to avoid overload

comptime  = nan(numel(exptMeta.phases)-1,3);  % 3 steps: prep data, stats, & plot
output = cell(3,1);   % will be skew & kurtosis before & after dB conversion

for p = 1:numel(exptMeta.phases)-1  % all but baseline
  st = tic;
  waitbar((p-1)/(numel(exptMeta.phases)-1), wb, ['Preparing ' ...
    exptMeta.abbr{p} ' ' spectype ' ' ...
    num2str(wMult) 'x tfRidges for regression with behavioral measures']);
  
  merged_dB_file = [exptMeta.datafolder 'tfRidge' filesep ...
    num2str(exptMeta.ratT.ratnums(r)) filesep exptMeta.abbr{p} '_raw_' ...
    num2str(exptMeta.ratT.ratnums(r)) 'TFAdBpow_' spectype '_' ...
    strrep(num2str(wMult),'.','_') 'x_tfRidge.mat'];
  
  if existfile_TEM(merged_dB_file)
    load(merged_dB_file)  % timelock
  else
    %% loop through trials, prepping data
    
    timelock  = cell(exptMeta.expected(p),1);   % 15-17 tones per phase
    
    for tn = 1:exptMeta.expected(p)   % trial # within phase
      %% define trial's neural data inputfile
      
      inputfile = [exptMeta.datafolder 'tfRidge' filesep num2str(exptMeta.ratT.ratnums(r)) ...
        filesep exptMeta.stimuli{1} num2str(tn) 'of' exptMeta.abbr{p} '_raw_' ...
        num2str(exptMeta.ratT.ratnums(r)) 'TFApow_' spectype '_'...
        strrep(num2str(wMult),'.','_') 'x_tfRidge.mat'];
      
      %% load tfRidge inputfile, if it exists
      
      if ~existfile_TEM(inputfile)
        warning(['Inputfile not found:  ' inputfile(numel(exptMeta.datafolder):end)])
        listing = dir([exptMeta.datafolder 'tfRidge' filesep ...
          num2str(exptMeta.ratT.ratnums(r)) filesep exptMeta.stimuli{1} ...
          num2str(tn) 'of*' num2str(exptMeta.ratT.ratnums(r)) '*' spectype '*' ...
          strrep(num2str(wMult),'.','_') 'x_tfRidge.mat']);
        if isempty(listing)
          warning('skipping trial')
          continue  % to next tone
        else  % check for both abbreviation & full phase name
          fileNdx = contains({listing.name},[exptMeta.abbr(p), exptMeta.phases(p)]);
          switch sum(fileNdx)
            case 0
              warning('skipping trial')
              continue  % to next tone
            case 1
              warning(['using this file instead: ' listing(fileNdx).name])
              inputfile = [listing(fileNdx).folder listing(fileNdx).name];
            otherwise
              warning('more than 1 filename matches the requested data')
              disp(join([{listing(fileNdx).name}' {listing(fileNdx).date}' ...
                cellstr(num2str([listing(fileNdx).bytes]'))], ...
                {', date: ',', bytes: '}))
              keyboard  % figure out the problem & select the best file
          end
        end
      end
      
      timelock{tn} = rmvlargefields_TEM(inputfile);
      
      %% correct some fields that have changed in powridges since these were calculated
      
      if isfield(timelock{tn},'freq')
        timelock{tn}.cfg.freq = timelock{tn}.freq;  % preserves freq in spite of FT's inability to detect its dimord
        timelock{tn} = rmfield(timelock{tn},'freq'); 	% allows FT to recognize as timelock instead of freq
      end
      if isfield(timelock{tn},'w')
        timelock{tn}.cfg.w = timelock{tn}.w;  % preserves w in spite of FT's inability to detect its dimord
        timelock{tn} = rmfield(timelock{tn},'w');
      end
      
      switch timelock{tn}.dimord
        case 'rpt_chan_time'
          for tr = 1:size(timelock{tn}.trialinfo,1)
            for ch = 1:numel(timelock{tn}.label)
              for t = 1:numel(timelock{tn}.time)
                if timelock{tn}.rFreq(tr,ch,t) + ...
                    timelock{tn}.cfg.w(timelock{tn}.cfg.freq == timelock{tn}.rFreq(tr,ch,t)) > 16
                  timelock{tn}.rplow(tr,ch,t) = NaN;
                end
              end
            end
          end
        case 'chan_time'
          for ch = 1:numel(timelock{tn}.label)
            for t = 1:numel(timelock{tn}.time)
              if timelock{tn}.rFreq(ch,t) + ...
                  timelock{tn}.cfg.w(timelock{tn}.cfg.freq == timelock{tn}.rFreq(ch,t)) > 16
                timelock{tn}.rplow(ch,t) = NaN;
              end
            end
          end
        otherwise
          error('unexpected dimord')
      end   % switch dimord
      
      %% verify timelock structure
      
      timelock{tn} = ft_datatype_timelock(timelock{tn});
      
    end   % for each trial
    
    %% make sure all trials' data were prepared
    
    omit = cellfun(@isempty,timelock);
    if sum(omit) > 1 || sum(~omit) < 15   % only expected omissions are in acquisition
      warning([exptMeta.abbr{p} ' only has ' num2str(sum(~omit)) ' trials'])
      if sum(~omit) == 0
        warning(['skipping ' exptMeta.abbr{p} ' for rat # ' ...
          num2str(exptMeta.ratT.ratnums(r))])
        continue  % to next block
      end
      keyboard  % figure out why, skip if < 3 good trials
    end
    
    %% merge trials
    
    timelock = ft_appendtimelock([],timelock{~omit});
    
    %% identify parameters of interest (those that match dimord)
    
    [ fields, fldoi, ~, ~, dimord ] = datafields_TEM( timelock );
    fields = fields(fldoi);
    tdim = find(ismember(dimord,'time'));
    
    %% check skew & kurtosis before dB transform
    
    skewpre = struct;  skewpost = struct;  kurtpre = struct;  kurtpost = struct;
    for param = 1:numel(fields)
      skewpre.(fields{param}) = skewness(timelock.(fields{param}),[],tdim);
      kurtpre.(fields{param}) = kurtosis(timelock.(fields{param}),[],tdim);
    end
    
    %% use FT to perform dB transform so there's a record in the previous cfgs
    % faster to do this in two steps, otherwise it runs it one element at a time
    
    cfg1 = [];
    cfg1.parameter  = fields(~ismember(fields,'rFreq'));
    cfg1.operation  = 'log10';
    
    cfg2 = cfg1;
    cfg2.operation  = 'multiply';
    cfg2.scalar     = 10;
    
    timelock_dB = ft_math(cfg2,ft_math(cfg1,timelock));
    timelock_dB.rFreq = timelock.rFreq;   % no dB conversion, so it isn't copied automatically
    timelock = timelock_dB;   % no need to have so many copies of the data
    clearvars timelock_dB
    
    %% compare skew & kurtosis after vs. before dB transform & plot if worse
    
    for param = 1:numel(fields)
      skewpost.(fields{param}) = skewness(timelock.(fields{param}),[],tdim);
      kurtpost.(fields{param}) = kurtosis(timelock.(fields{param}),[],tdim);
      change = abs(skewpost.(fields{param})) - abs(skewpre.(fields{param}));
      if any(any(change > 0 & ...   % increased magnitude of skew
          abs(skewpost.(fields{param})) > 2))   % resulting in a value far from normal
        warning('dB transform made skew *worse*')
        figure('Name', [num2str(exptMeta.ratT.ratnums(r)) ...
          exptMeta.abbr{p} num2str(tn) fields{param} '_skew'])
        [~,~,ic] = unique(change);
        scatter(skewpre.(fields{param}), skewpost.(fields{param}), ...
          36.*(numel(change)+2-ic), ...   % bigger change, larger circle
          1:numel(change));  % channels color coded from blue(AD01) to red(AD16)
        colormap(jet);  hold all;
        plot([0 max(abs([skewpre.(fields{param})(:); skewpost.(fields{param})(:)]))], ...
          [0 -max(abs([skewpre.(fields{param})(:); skewpost.(fields{param})(:)]))])
        title([strjoin(timelock.label(change > 0.05 & ...   % increased magnitude of skew, resulting in a value far from normal)
          abs(skewpost.(fields{param})(:)) > 0.5)) ' got worse'])
        % keyboard
      end
      change = kurtpost.(fields{param}) - kurtpre.(fields{param});
      if any(any(change > 0 & ...  % increased kurtosis
          kurtpost.(fields{param}) > 5))  % resultant value much greater than normal distribution (3)
        warning('dB transform made kurt *worse*')
        figure('Name', [num2str(exptMeta.ratT.ratnums(r)) ...
          exptMeta.abbr{p} num2str(tn) fields{param} '_kurt'])
        [~,~,ic] = unique(change);
        scatter(kurtpre.(fields{param}), kurtpost.(fields{param}), ...
          36.*(numel(change)+2-ic), ...   % bigger change, larger circle
          1:numel(change));  % channels color coded from blue(AD01) to red(AD16)
        colormap(jet);  hold all;
        plot([min([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)]) max([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)])], ...
          [min([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)]) max([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)])], ...
          [min([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)]) max([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)])], [3 3], ...
          [3 3], [min([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)]) max([kurtpre.(fields{param})(:); kurtpost.(fields{param})(:)])])
        title([strjoin(timelock.label(change > 0 & ...
          kurtpost.(fields{param})(:) > 5)) ' got worse'])
        % keyboard
      end   % if kurtosis increased beyond that of a normal distribution
    end   % for each parameter
    
    output{p} = struct('kurtpre',kurtpre, 'kurtpost',kurtpost, ...
      'skewpre',skewpre, 'skewpost',skewpost);
    
    %% save merged, dB-transformed file
    
    disp(['saving timelock to ' merged_dB_file])
    save(merged_dB_file,'timelock')

  end
  
  %% identify parameters of interest (those that match dimord)
    
  [ fields, fldoi ] = datafields_TEM( timelock );
  fields = fields(fldoi);
    
  %% downsample timelock to average +/-std of each measure in 30s BDA windows
  
  timelock_DS = rmfield(timelock,fields);   % copy all except fields of interest
  timelock_DS.time = [-15 15 45]; 	% before/during/after
  %   trlclrs = jet(size(timelock.trialinfo,1));
  for param = 1:numel(fields)
    timelock_DS.([fields{param} '_mean']) = nan(size(timelock.trialinfo,1),...
      numel(timelock.label),numel(timelock_DS.time));
    timelock_DS.([fields{param} '_std']) = timelock_DS.([fields{param} '_mean']);
    for tp = 1:numel(timelock_DS.time)
      timelock_DS.([fields{param} '_mean'])(:,:,tp) = ...
        mean(timelock.(fields{param})(:,:, ...
        abs(timelock.time - timelock_DS.time(tp)) < 15), 3, 'omitnan');
      timelock_DS.([fields{param} '_std'])(:,:,tp) = ...
        std(timelock.(fields{param})(:,:, ...
        abs(timelock.time - timelock_DS.time(tp)) < 15), 0, 3, 'omitnan');
    end
%     fig = figure('Name', [num2str(exptMeta.ratT.ratnums(r)) ...
%       exptMeta.abbr{p} ' ' fields{param}]);
%     clf;  fig.WindowStyle = 'docked'; sp = 1;
%     for ch = 1:numel(timelock.label)
%       if ismember(timelock.label{ch}, ...
%           [exptMeta.ratT.mPFC(r) exptMeta.ratT.BLA(r)])
%         subplot(2,1,sp);
%         eh = errorbar(squeeze(timelock_DS.rFreq_mean(:,ch,:))', ...
%           squeeze(timelock_DS.rFreq_std(:,ch,:))');
%         for tr = 1:numel(eh)
%           eh(tr).Color = trlclrs(tr,:);
%         end
%         axis tight
%         sp = sp + 1;  % next subplot
%       end
%     end
  end
  comptime(p,1) = toc(st);
  
  %% reduce to subset of trials
  
  st = tic;
  
  cfg = [];
  cfg.trials = find(timelock_DS.trialinfo(:,1) < exptMeta.expected(p));   % not the last trial, as it won't have a next-trial-BSR
  cfg.trials(isnan(BSR(r-sum(exptMeta.ratT.excluded(1:r-1)), ...
    sum(exptMeta.expected(1:p-1)) + cfg.trials + 1))) = [];   % not any trial where next BSR is missing
  cfg.trials(any(any(isnan(timelock_DS.rFreq_mean(cfg.trials,:,:)),3),2)) = [];   % not any trial containing NaNs for ridge freq
  if numel(cfg.trials) > 14  % not more than 14 trials
    cfg.trials = cfg.trials(end-13:end);
  end
  
  timelock = ft_selectdata(cfg,timelock_DS);
  
  %% define parameters of stat test & name outputfile
  
  cfg = [];
  cfg.statistic         = 'ft_statfun_indepsamplesregrT';
  cfg.method            = 'montecarlo';
  cfg.correctm          = 'max';
  cfg.tail              = 0;
  cfg.alpha             = 0.025;
  cfg.numrandomization  = 1000;
  
  % regress tfRidge metrics for each tone with BSR to the *NEXT* tone
  cfg.design  = BSR(r-sum(exptMeta.ratT.excluded(1:r-1)), ...
    sum(exptMeta.expected(1:p-1)) + timelock.trialinfo(:,1) + 1);
  if numel(unique(cfg.design)) < 3
    warning(['skipping ' exptMeta.abbr{p} ...
      ' because of < 3 unique behavioral values'])
    continue  % to next block
  end
  
  cfg.ivar    = 1;  % uvar = ivar (between-UO)
  
  %% loop through each field, running stats separately
  
  [fields,fldio] = datafields_TEM(timelock);
  fields = fields(fldio);
  stat = cell(size(fields));
  
  for param = 1:numel(fields)
    cfg.parameter = fields{param};
    cfg.outputfile  = insertBefore(replace(merged_dB_file, ...
      [filesep 'tfRidge' filesep], [filesep 'RidgeVBehav' filesep]), '.mat', ...
      ['_' fields{param} '_vs_NextTrlBSR_stat' erase(cfg.statistic,'ft_statfun')]);
    if isfield(cfg,'clusterthreshold') && ...
        strcmp(cfg.clusterthreshold,'nonparametric_individual')
      cfg.outputfile = insertBefore(cfg.outputfile,'.mat','_NPindiv');
    end
    if isfield(cfg,'orderedstats') && istrue(cfg.orderedstats)
      cfg.outputfile = insertBefore(cfg.outputfile,'.mat','_ordered');
    end
    
    %% run stat test
    
%     if existfile_TEM(cfg.outputfile)
%       stat{param} = rmvlargefields_TEM(cfg.outputfile);
%     else
      waitbar((p-2/3)/(numel(exptMeta.phases)-1), wb, ...
        ['Running ' erase(cfg.statistic,'ft_statfun_') ' on ' exptMeta.abbr{p} ...
        ' ' spectype ' vs. next trial BSR for rat #' num2str(exptMeta.ratT.ratnums(r))]);
      
      stat{param} = ft_timelockstatistics(cfg, timelock);
%     end
  end
  comptime(p,2) = toc(st);  % record time only if stats were calculated, not just loaded

  %% print & plot (top 10/nearly) significant correlations of tfRidge metrics & next trial BSR
  
  st = tic;
  waitbar((p-1/3)/(numel(exptMeta.phases)-1), wb, ...
    ['visualizing results of ' erase(cfg.statistic,'ft_statfun_') ' on ' exptMeta.abbr{p} ...
    ' ' spectype ' vs. next trial BSR for rat #' num2str(exptMeta.ratT.ratnums(r))]);
  
  for param = 1:numel(stat)
  pos = [];
  if isempty(stat{param}.posclusters)
    pos.n = 0;
    pos.I = [];  % no index because there are no clusters
  else
    [pos.p,pos.I] = sort([stat{param}.posclusters.prob]);
    pos.n = find(pos.p > 0.025,1,'first') - 1;
  end
  neg = [];
  if isempty(stat{param}.negclusters)
    neg.n = 0;
    neg.I = [];  % no index because there are no clusters
  else
    [neg.p,neg.I] = sort([stat{param}.negclusters.prob]);
    neg.n = find(neg.p > 0.025,1,'first') - 1;
  end
  bestch = zeros(pos.n+neg.n+2,1);
  disp([newline 'Found clusters with significant positive (' ...
    num2str(pos.n) ') and negative (' num2str(neg.n) ')' newline ...
    'correlations with next trial BSR within ' exptMeta.abbr{p} newline])
  
  cfg =[];
  cfg.layout = [exptMeta.configfolder 'layout_' exptMeta.ratT.MWA{r} '_' exptMeta.ratT.side{r} '.mat'];
  cfg.parameter = 'stat';
  cfg.feedback  = 'no';
  cfg.gridscale = 2*numel(stat{param}.label) + 1;
  ft_clusterplot(cfg,stat{param});  % doesn't work unless freq or time is singleton
  
  %% visualize positive correlation clusters
  
  for n = 1:(pos.n + 1) % may plot one that's not considered significant
    if n > 10 || numel(pos.I) < n
      break  % out of for loop
    end
    cI = pos.I(n);  % cluster index
    I = find(stat{param}.posclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{param}.posclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat{param}.freq(min(f)) stat{param}.freq(max(f))];
    trange = [stat{param}.time(min(t)) stat{param}.time(max(t))];
    clustpowpertrl = nan(numel(I),numel(timelock));   % aggregate cluster power over trials
    for tn = find(~omit)'
      clustpowpertrl(:,tn) = timelock.powspctrm(I);
    end
    clustpowpertrl(:,omit) = [];
    
    fig = figure(p*100+n); clf; fig.WindowStyle = 'docked';
    fig.PaperPositionMode = 'auto';
    % plot next trl BSR vs. mean +/- std for each chan/freq/timebin w/in cluster
    subplot(1,2,1); hold all
    X = repmat(stat{param}.cfg.design,size(clustpowpertrl,1),1);
    CC = corrcoef(X(:), clustpowpertrl(:));
    [pc,ErrorEst] = polyfit(X(:), clustpowpertrl(:), 3);   % fit cubic model
    pop_fit = polyval(pc, stat{param}.cfg.design, ErrorEst);
    plot(X(:),clustpowpertrl(:),'+', stat{param}.cfg.design,mean(clustpowpertrl),'-', ...
      stat{param}.cfg.design,pop_fit,'-');
    axis tight; xlabel('BSR in response to *NEXT* Tone'); ylabel('Power (dB)');
    legend({'chan/time/freq bins','mean per trial','cubic fit'}, ...
      'Location','Best')
    
    title([strjoin(stat{param}.label(ch)) newline ...
      'powspctrms are positively correlated with next trial BSR within ' ...
      exptMeta.abbr{p} newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s, (p = ' ...
      num2str(stat{param}.posclusters(cI).prob) ', overall coeff = ' num2str(CC(2)) ')'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat{param});
    
    print([exptMeta.figurefolder 'PosCorr' num2str(n) ...
      stat{param}.cfg.outputfile(find(stat{param}.cfg.outputfile == filesep,1,'last')+1:end-4)], ...
      '-dpng','-r0')
    %     close(fig)
  end
  
  %% visualize negative correlation clusters
  
  for n = 1:(neg.n + 1) % may plot one that's not considered significant
    if n > 10 || numel(neg.I) < n
      break  % out of for loop
    end
    cI = neg.I(n);  % cluster index
    I = find(stat{param}.negclusterslabelmat == cI);
    [ch,f,t] = ind2sub(size(stat{param}.negclusterslabelmat),I);
    bestch(n) = mode(ch);
    ch = unique(ch); f = unique(f); t = unique(t);  % have to use a block around these, rather than individual pixels, due to memory issues
    frange = [stat{param}.freq(min(f)) stat{param}.freq(max(f))];
    trange = [stat{param}.time(min(t)) stat{param}.time(max(t))];
    trlns = nan(1,numel(timelock));
    clustpowpertrl = nan(numel(I),numel(timelock));   % aggregate cluster power over trials
    for tn = find(~cellfun(@isempty,timelock))'
      trlns(tn) = timelock.trialinfo(1,1);
      clustpowpertrl(:,tn) = timelock.powspctrm(I);
    end
    clustpowpertrl(:,isnan(trlns)) = [];
    
    fig = figure(p*110+n); clf; fig.WindowStyle = 'docked';
    fig.PaperPositionMode = 'auto';
    % plot next trl BSR vs. mean +/- std for each chan/freq/timebin w/in cluster
    subplot(1,2,1); hold all
    X = repmat(stat{param}.cfg.design,size(clustpowpertrl,1),1);
    CC = corrcoef(X(:), clustpowpertrl(:));
    [pc,ErrorEst] = polyfit(X(:), clustpowpertrl(:), 3);   % fit cubic model
    pop_fit = polyval(pc, stat{param}.cfg.design, ErrorEst);
    plot(X(:),clustpowpertrl(:),'+', stat{param}.cfg.design,mean(clustpowpertrl),'-', ...
      stat{param}.cfg.design,pop_fit,'-');
    axis tight; xlabel('BSR in response to *NEXT* Tone'); ylabel('Power (dB)');
    legend({'chan/time/freq bins','mean per trial','cubic fit'}, ...
      'Location','Best')
    
    title([strjoin(stat{param}.label(ch)) newline ...
      'powspctrms are negatively correlated with next trial BSR within ' ...
      exptMeta.abbr{p} newline ...
      'at ' num2str(frange(1)) ' - ' num2str(frange(2)) ' Hz, from ' ...
      num2str(trange(1)) ' - ' num2str(trange(2)) ' s, (p = ' ...
      num2str(stat{param}.negclusters(cI).prob) ', overall coeff = ' num2str(CC(2)) ')'])
    
    % plot topographic extent of change in this time-freq cluster
    cfg.ylim = frange; cfg.xlim = trange;
    subplot(1,2,2);
    ft_topoplotER(cfg,stat{param});
    
    print([exptMeta.figurefolder 'NegCorr' num2str(n) ...
      stat{param}.cfg.outputfile(find(stat{param}.cfg.outputfile == filesep,1,'last')+1:end-4)], ...
      '-dpng','-r0')
    %     close(fig)
  end
  
  %% plot stat
  
  fig = figure(p*100); clf; fig.WindowStyle = 'docked';
  cfg=[];
  cfg.channel         = mode(bestch(bestch ~= 0));
  if isempty(cfg.channel);    cfg.channel = exptMeta.ratT.mPFC{r};     end
  cfg.zlim            = quantile(stat{param}.stat(:),[0.025 0.975]);
  cfg.parameter       = 'stat';
  cfg.maskparameter   = 'mask';
  cfg.maskstyle       = 'outline';
  cfg.feedback        = 'no';
  plotFTmatrix_TEM(cfg,stat{param});
  title(['Correlations with ' exptMeta.abbr{p} ' next trial BSR'])
  
  fig.PaperPositionMode = 'auto';
  print([exptMeta.figurefolder 'CorrSpectrogram_' stat{param}.cfg.outputfile(...
    find(stat{param}.cfg.outputfile == filesep,1,'last')+1:end-4)], '-dpng','-r0')
  %   close(fig)
  end
  
  comptime(p,3) = toc(st);
end   % for each block

%% clean up

% output = comptime;
close(wb);

end   % function
