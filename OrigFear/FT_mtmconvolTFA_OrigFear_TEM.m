%% Calculate raw spectrograms & coherograms using mtmfft in moving windows

CleanSlate  % provides a clean slate to start working with new data/scripts

info_origfear   % load all background info & final parameters

zthresh = 15;   % analyze data cleaned using this artifact threshold
cthresh = 3;    % and this clipping threshold
redo = false;   % to ignore & overwrite old files

errlog = cell(size(ratT,1),numel(allchs));   % MEs saved w/in tr# cells

%% full loop

for r = find(~ratT.excluded)'   % may be better to run a smaller batch of rats on multiple computers
  %% define outputfile
  
  outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllTones' num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
  
  %% check if it exists
  
  if exist(outputfile,'file') && ~redo
        errlog{r} = ['mtmconvolTFA already calculated for Rat #' ...
          num2str(ratT.ratnums(r)) '. Skipping.'];
        warning(errlog{r})
        continue  % to next rat
  end
  
  %% define inputfile
  
  inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' num2str(zthresh) '_clip' num2str(cthresh) ...
    '_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
  
  %% check for input data
  
  if ~exist(inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ...
      ' because ' inputfile ' was not found.'])
    continue
  end
  
  %% load input data (all channels, tone trials, artifacts replaced with nans)
  
  disp(['Loading allch data for rat #' num2str(ratT.ratnums(r))])
  S = load(inputfile,'data');
  data = S.data;
  S = [];   % use empty set instead of clearvars inside parfor loop
  
  %% select channels
  
  if ~ratT.finalch(r)
    [artifact, count] = artifact_nan(data);   % count NaNs on each channel
    fig = figure(r);  clf;  fig.WindowStyle = 'docked';
    imagesc(count,[0 6000]);  title(ratT.ratnums(r));   ylabel('Trials');
    xticks(1:numel(data.label));  xticklabels(data.label);
    for a = 1:numel(regions)
      % also look at wavelet spectrograms for fear patterns
      % and histology for likely target hits
      bestchs(r).(regions{a}) = {input(['What is the best ' region ...
        ' channel?  '],'s')}; %#ok<SAGROW> preallocated in info_origfear
    end
  end
  
  cfg = [];
  for a = 1:numel(regions)
    cfg.channel{a} = ratT.(regions{a}){r};
  end
  
  data2ch = ft_selectdata(cfg, data);
  data2ch.label = regions(~strcmpi('none', cfg.channel));   % rename each
  % channel according to its region, necessary to later average across rats
  
  data = [];
  
  %% mark & remove artifacts
  
  cfg = [];
  cfg.artfctdef.nan.artifact  = artifact_nan(data2ch);
  cfg.artfctdef.reject        = 'partial';
  cfg.artfctdef.minaccepttim  = min(mtmc.t_ftimwin);
  
  data2ch = ft_rejectartifact(cfg,data2ch);
  
  %% separate baseline & break into sub-trials no longer than mtmc.pad
  
  cfg = [];
  cfg.trials = data2ch.trialinfo(:,2) == 0; % wherever there's no stimulus type
  cfg.length    = mtmc.pad;
  cfg.overlap   = 0;
  
  dataBL = ft_redefinetrial(cfg, data2ch);
  
  %% calculate baseline separately
  
  cfg = mtmc;   % parameters defined in info_origfear
  cfg.toi         = 0:min(mtmc.t_ftimwin)/2:3600;
  cfg.keeptrials  = 'no';
  cfg.outputfile  = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'Baseline' num2str(ratT.ratnums(r)) 'mtmconvolTFA.mat'];
  
  tmp = ft_freqanalysis(cfg, dataBL); %#ok<NASGU> saved to file
  %%% breaks on single channel case because of powandcsd output.  trying
  %%% different approach to artifact removal to conserve all channels.
  %%% will return to this version and use if statement to change single
  %%% channel data to pow only output if that doesn't work.
  
  %% trim tone-trials to core mtmc.pad time
  
  cfg = [];
  cfg.trials  = data2ch.trialinfo(:,2) == 1;   % wherever there's a CS+
  cfg.toilim  = [median(mtmc.toi)-mtmc.pad/2+1/fsample ...
    median(mtmc.toi)+mtmc.pad/2-1/fsample];   % cut 2 samples to avoid rounding errors
  
  dataT = ft_redefinetrial(cfg, data2ch);
  
  %% calculate all tone trials together
  % try this first - if memory causes problems, switch back to looping
  % through trials as in wavTFAbyChTrl
  
  cfg = mtmc;   % parameters defined in info_origfear
  cfg.keeptrials  = 'yes';
  
  tmp = ft_freqanalysis(cfg, dataT);
  
  %% merge sub-trials back into tone-trials & save
  
  trlinfo = unique(tmp.trialinfo,'rows','stable');
  freq = struct(tmp);
  for df = fieldnames(tmp)'
    dims = size(tmp.(df{1}));
    if ~any(dims == size(tmp.trialinfo,1))
      freq.(df{1}) = tmp.(df{1});
    elseif dims(1) == size(tmp.trialinfo,1)
      freq.(df{1}) = nan([size(trlinfo,1),dims(2:end)]);
      for tr = 1:size(trlinfo,1)  % trial # across all phases
        st = ismember(tmp.trialinfo, trlinfo(tr,:), 'rows');
        freq.(df{1})(tr,:,:,:) = mean(tmp.(df{1})(st,:,:,:),1,'omitnan');
      end
    else
      error('add alternatives to dim(1) == # of trials')
    end
  end
  
  save(outputfile,'freq');
    
  %       catch ME
  %         warning(ME.message);
  %         errlog{r,ch}{tr} = ME;
  %       end
end