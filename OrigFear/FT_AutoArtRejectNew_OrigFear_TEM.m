%% Completely automated artifact rejection!
% process each channel independently, removing clipping & large (e.g., shock)
% artifacts based on automated thresholds, so no human intervention is required!

CleanSlate

info_origfear  % load all background info (filenames, etc)

zthresh = 'Shock'; % z-score threshold for large artifacts based on min(max(z-score during shock trials))
cthresh = 3;  % clipping threshold in uV of the 2nd derivative of the data
redo = false;  % to ignore & overwrite old files
interactrat = true;   % to select visual artifacts per rat & review all channels after automated detection
interactch = true;   % to preview z-thresholds & select visual artifacts per channel
mtmc = get_cfg_TEM('mtmconvol','OrigFear');

%% preallocate variables that aggregate info across all rats

nancnt = cell(size(ratT,1), 1);  % rat cells will contain chndx x trl matrices

excludech = false(size(ratT,1), numel(allchs)); % initialize false, will be
% set to true if channel is missing from data or excluded based on artifacts

%% full loop

for r = find(~ratT.excluded)'
  cfg = [];
  
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  cfg.inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'RawLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % Clean LFP data with individual channel artifacts replaced with NaNs,
  % remerged to include all channels
  cfg.outputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' zthresh '_clip' num2str(cthresh) ...
    '_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
  
  %% check for output file
  if exist(cfg.outputfile,'file') && ~redo
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' ...
      cfg.outputfile(numel(datafolder):end) ' already exists.'])
    continue
  end
  
  %% check for input data
  
  if ~exist(cfg.inputfile,'file')
    warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' ...
      cfg.inputfile(numel(datafolder):end) ...
      ' was not found. Run FT_preproc_OrigFear_TEM.m first.'])
    continue
  end
  
  %% load inputfile
  
  data = rmvlargefields_TEM(cfg.inputfile);
  
  %% collect appropriate z-score thresholds for each channel
  
  tmpdat = [data.trial{:}];
  meanch = nan(size(data.label));
  stdch = nan(size(data.label));
  
  for ch = 1:numel(data.label)
    meanch(ch) = mean(abs(tmpdat(ch,:)));
    stdch(ch) = std(abs(tmpdat(ch,:)));
  end
  
  zscores = nan(numel(data.label),numel(data.trial));
  
  for tr = 1:numel(data.trial)
    zscores(:,tr) = max((abs(data.trial{tr})-meanch)./stdch,[],2);
  end
  
  zthreshn = floor(max(min(zscores(:, ...
    ismember(data.trialinfo, [(11:17)' ones(7,2)], 'rows')))));
  %%% this works okay (catching some shocks on all channels) but has no obvious
  %%% rationale, so I'm just going to do clipping and shock TIMES instead
  
  %% define parameters of artifact rejection
  
  cfg.interactsubj                    = interactrat;
  cfg.interactch                      = interactch;
  
  cfg.artfctdef.clip.channel          = 'all';
  cfg.artfctdef.clip.pretim           = 0.1;
  cfg.artfctdef.clip.psttim           = 0.1;
  cfg.artfctdef.clip.timethreshold    = 0.05;     % s
  cfg.artfctdef.clip.amplthreshold    = cthresh;  % uV
  
  cfg.artfctdef.zvalue.channel        = 'all';
  cfg.artfctdef.zvalue.cutoff         = zthreshn;
  cfg.artfctdef.zvalue.trlpadding     = 0;
  cfg.artfctdef.zvalue.fltpadding     = 0;
  cfg.artfctdef.zvalue.artpadding     = 0.1;
  cfg.artfctdef.zvalue.rectify        = 'yes';
  
  cfg.artfctdef.minaccepttim          = 0.25;
  
  %% reject artifacts
  
  [cleandata] = AutoArtReject_TEM(cfg, data);
  
end