function do_preproc_OrigFear_TEM( r )
% DO_PREPROC_ORIGFEAR_TEM defines trials, loads data, and rejects artifacts
%
%   Currently skipping what was already done by FT_preproc_OrigFear_TEM and
%     using those outputfiles as input to this function, which will only perform
%     artifact rejection, removing shock times (continuing as long as most
%     channels are still clipping on most trials), and then rejecting irregular
%     ICA components.
%
%   Depends on global variables defined in info_origfear:  datafolder, ratT
%
% written 6/7/17 by Teresa E. Madsen, Ph.D.

%% declare global variables

global datafolder configfolder ratT

%% Load inputfile

% Raw LFP data divided into long, non-overlapping tone-triggered trials, merged
% across all recordings for each rat
inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
  'RawLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
  
data = rmvlargefields_TEM(inputfile);   % strip excess historical metadata 

%% FIXME: find clipping per channel (& rat) around each shock time,
% determine median length of clipping artifact & set that as shockt(2)

% Define shock artifacts
shockt      = [29.25 30.75];   % time range to remove from shock trials

data = ft_datatype_raw(data,'hassampleinfo','yes');
  
  shkart = NaN(7,2);
  
  for shk = 1:7
    assert(isequal(data.trialinfo(shk+10,:),[shk+10,1,1]),'mismatched trialinfo')
    samp = data.sampleinfo(shk+10,1):data.sampleinfo(shk+10,2);
    assert(isequal(size(samp),size(data.time{shk+10})),'samples don''t match timepoints')
    shkart(shk,1) = samp(find(data.time{shk+10} < shockt(1),1,'last'));
    if any(data.time{shk+10} > shockt(2))
      shkart(shk,2) = samp(find(data.time{shk+10} > shockt(2),1,'first'));
    else
      shkart(shk,2) = samp(end);
    end
  end
  
  % eliminate shock trials that have already been cut off before the shock
  shkart(shkart(:,1) == shkart(:,2),:) = [];  
  
  %% remove shock artifacts & any NaNs
  
  cfg = [];
  cfg.artfctdef.shock.artifact  = shkart;
  cfg.artfctdef.nan.artifact    = artifact_nan_TEM(data);
  cfg.artfctdef.reject          = 'partial';
  
  data = ft_rejectartifact(cfg,data);

%% perform ICA (or load if already done)
  
outputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
  'ICAofLFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];

if existfile_TEM(outputfile)
  ic_data = rmvlargefields_TEM(outputfile);
else
  cfg = [];
  cfg.outputfile = outputfile;

  ic_data = ft_componentanalysis(cfg,data);
end

%% FIXME:  try to programmatically decide on components to reject

timax = cell(size(ic_data.time));   % time axis
t0 = zeros(size(ic_data.time));     % time zero per trial
cmeans = nan(numel(ic_data.trial),numel(ic_data.label));
cstds = nan(numel(ic_data.trial),numel(ic_data.label));
cskews = nan(numel(ic_data.trial),numel(ic_data.label));
timax{1} = 1:numel(ic_data.time{1});            % index of each timestamp
t0(1) = find(ic_data.time{1} > 0, 1, 'first');  % index of 1st timestamp after 0
for tr = 2:numel(ic_data.trial)
  timax{tr} = timax{tr-1}(end) + (1:numel(ic_data.time{tr}));
  t0(tr) = timax{tr-1}(end) + find(ic_data.time{tr} > 0, 1, 'first');
end
for c = 1:numel(ic_data.label)
  fig = figure(c); clf; fig.WindowStyle = 'docked'; ax = gca; hold all
  for tr = 1:numel(ic_data.trial)
    plot(timax{tr},ic_data.trial{tr}(c,:));
    cmeans(tr,c) = mean(ic_data.trial{tr}(c,:));
    cstds(tr,c) = std(ic_data.trial{tr}(c,:));
    cskews(tr,c) = skewness(ic_data.trial{tr}(c,:));
  end
  axis tight
  ax.XTick = t0;  ax.XTickLabel = cellstr(num2str(ic_data.trialinfo(:,1)));
end
figure; subplot(3,1,1); imagesc(cmeans'); colormap(jet); colorbar;
subplot(3,1,2); imagesc(cstds'); colormap(jet); colorbar;
subplot(3,1,3); imagesc(cskews'); colormap(jet); colorbar;

%% visualize results & manually select components to remove

cfg = [];
cfg.viewmode = 'component';
cfg.continuous = 'yes';
cfg.blocksize = 3600;
cfg.layout = [configfolder 'layout_' ratT.MWA{r} '_' ratT.side{r} '.mat'];

cfg = ft_databrowser(cfg,ic_data)
keyboard;
rmvcn = input('Which component #s should be removed? (e.g., 1:3 or [6 8])  ');

%% remove selected components & review effect
  
if ~isempty(rmvcn)
  cfg = [];
  cfg.component = rmvcn;
  data_iccleaned = ft_rejectcomponent(cfg, ic_data);
  
  %% review cleaned data
  
  cfg = [];
  cfg.viewmode = 'vertical';
  cfg.continuous = 'no';
  
  cfg = ft_databrowser(cfg,data_iccleaned);
  data = data_iccleaned;
end

%% save output

outputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
  'AllClean_shockt_ICA_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];

save(outputfile,'data');

end
