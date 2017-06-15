function endclip = do_preproc_OrigFear_TEM( r )
% DO_PREPROC_ORIGFEAR_TEM defines trials, loads data, and rejects artifacts
%
%   Currently skipping what was already done by FT_preproc_OrigFear_TEM and
%     using those outputfiles as input to this function, which will only perform
%     artifact rejection:  removing shock times (continuing as long as most
%     channels are still clipping on most trials) and then rejecting irregular
%     ICA components.
%
%   Output is a temporary variable to aggregate the maximum clipping times from
%     channels and shock trials across rats.
%
%   Depends on global variables defined in info_origfear.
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
data = ft_datatype_raw(data,'hassampleinfo','yes');

%% redefine trials to include at least 75s before & after each tone onset
% will allow equal data lengths for activation vs. baseline comparison

cfg = [];
if isfield(data.cfg,'trl')
  cfg.trl = data.cfg.trl;
else
  cfg.trl = [data.sampleinfo round(cellfun(@min,data.time)'*data.fsample) ...
    data.trialinfo];
end
for tr = find(cfg.trl(:,4) ~= 1)'  % skip 1st trial of any recording session
  if cfg.trl(tr,3) > -75*data.fsample
    adjust = cfg.trl(tr,3) + 75*data.fsample;   % # of samples to shift trials by
    cfg.trl(tr-1,2) = cfg.trl(tr-1,2) - adjust;
    cfg.trl(tr,[1 3]) = cfg.trl(tr,[1 3]) - adjust;
  end
end

data = ft_redefinetrial(cfg,data);

%% FIXME: find clipping per channel (& rat) around each shock time,
% determine median length of clipping artifact & set that as shockt(2)
%%% otherwise, this cell is unnecessary

cfg = [];
cfg.trials = find(data.trialinfo(:,3) == 1 & data.trialinfo(:,1) > 10);
cfg.toilim = [25 40];

shock_data = ft_redefinetrial(cfg, data);

cfg = [];
cfg.absdiff = 'yes';
    
shock_data = ft_preprocessing(cfg,shock_data);
% figure; hold all;
endclip = nan(numel(shock_data.trial),numel(shock_data.label));
for tr = 1:numel(shock_data.trial)
  for ch = 1:numel(shock_data.label)
%   plot(shock_data.time{tr},shock_data.trial{tr}', ...
%     'DisplayName',num2str(shock_data.trialinfo(tr,:)))
%   plot(shock_data.time{tr}(1:(end-1)), ...
%     movmax(abs(diff(shock_data.trial{tr},1,2)),50,2)')    
  endclip(tr,ch) = shock_data.time{tr}(...
    find(movmax(abs(diff(shock_data.trial{tr}(ch,:),1,2)),50,2) < 3,1,'last'));
  end
end

% cfg                                 = [];
%     cfg.artfctdef.clip.channel          = 'AD*';
%     cfg.artfctdef.clip.pretim           = 0.25;
%     cfg.artfctdef.clip.psttim           = 0.25;
%     cfg.artfctdef.clip.timethreshold    = 0.05;   % s
%     cfg.artfctdef.clip.amplthreshold    = 3;      % uV
%     
%     [~, artifact.clip] = ft_artifact_clip(cfg,shock_data);
%     
%     for tr = 1:numel(shock_data.trial)
%       clipintrl = [artifact.clip(:,1) >= shock_data.sampleinfo(tr,1) & ...
%         artifact.clip(:,1) <= shock_data.sampleinfo(tr,2), ...
%         artifact.clip(:,2) >= shock_data.sampleinfo(tr,1) & ...
%       	artifact.clip(:,2) <= shock_data.sampleinfo(tr,2)];
%       if ~any(clipintrl(:))
%         warning(['no clipping artifacts contained within limits of trial ' ...
%           num2str(tr) ' - skipping'])
%       elseif ~clipintrl(find(clipintrl(:,1),1,'last'),2)  % last clip to start w/in trial doesn't end w/in it
%         warning(['clipping artifact extends beyond end of trial ' ...
%           num2str(tr) ' - skipping'])
%       else
%         endclip(tr) = shock_data.time{tr}(round(...
%           artifact.clip(find(clipintrl(:,1),1,'last'),2) - ...
%           shock_data.sampleinfo(tr,1)));
%       end
%     end
    
%     keyboard  % change shockt if necessary
end
% %% Define shock artifacts
% 
% shockt      = [29.25 31];   % time range to remove from shock trials
%   
% shkart = NaN(7,2);
%   
%   for shk = 1:7
%     assert(isequal(data.trialinfo(shk+10,:),[shk+10,1,1]),'mismatched trialinfo')
%     samp = data.sampleinfo(shk+10,1):data.sampleinfo(shk+10,2);
%     assert(isequal(size(samp),size(data.time{shk+10})),'samples don''t match timepoints')
%     shkart(shk,1) = samp(find(data.time{shk+10} < shockt(1),1,'last'));
%     if any(data.time{shk+10} > shockt(2))
%       shkart(shk,2) = samp(find(data.time{shk+10} > shockt(2),1,'first'));
%     else
%       shkart(shk,2) = samp(end);
%     end
%   end
%   
%   % eliminate shock trials that have already been cut off before the shock
%   shkart(shkart(:,1) == shkart(:,2),:) = [];  
%   
%   %% remove shock artifacts & any NaNs (which break the ICA)
%   
%   cfg = [];
%   cfg.artfctdef.shock.artifact  = shkart;
%   cfg.artfctdef.nan.artifact    = artifact_nan_TEM(data);
%   cfg.artfctdef.reject          = 'partial';
%   
%   data = ft_rejectartifact(cfg,data);
% 
% %% perform ICA (or load if already done)
%   
% outputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
%   'ICAofLFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
% 
% if existfile_TEM(outputfile)
%   ic_data = rmvlargefields_TEM(outputfile);
% else
%   cfg = [];
%   cfg.outputfile = outputfile;
% 
%   ic_data = ft_componentanalysis(cfg,data);
% end
% 
% %% visualize results in the time domain
% 
% cfg = []; cfg.toilim = [-inf 0];
% before_ic_data = ft_redefinetrial(cfg, ic_data);
% before_ic_data.trialinfo = [before_ic_data.trialinfo ...
%   ones(size(before_ic_data.trialinfo,1),1)];
% 
% cfg = []; cfg.toilim = [0 30];
% during_ic_data = ft_redefinetrial(cfg, ic_data);
% during_ic_data.trialinfo = [during_ic_data.trialinfo ...
%   2*ones(size(during_ic_data.trialinfo,1),1)];
% 
% cfg = []; cfg.toilim = [30 inf];
% after_ic_data = ft_redefinetrial(cfg, ic_data);
% after_ic_data.trialinfo = [after_ic_data.trialinfo ...
%   3*ones(size(after_ic_data.trialinfo,1),1)];
% 
% cfg = []; cfg.appenddim = 'rpt';
% merged_ic_data = ft_appenddata(cfg,before_ic_data,during_ic_data,after_ic_data);
% 
% [~,trlord] = sort(merged_ic_data.sampleinfo(:,1));
% merged_ic_data.sampleinfo = merged_ic_data.sampleinfo(trlord,:);
% merged_ic_data.trialinfo = merged_ic_data.trialinfo(trlord,:);
% merged_ic_data.trial = merged_ic_data.trial(trlord);
% merged_ic_data.time = merged_ic_data.time(trlord);
% 
% timax = cell(size(merged_ic_data.time));   % time axis
% t0 = zeros(size(merged_ic_data.time));     % time zero per trial
% cmeans = nan(numel(merged_ic_data.trial),numel(merged_ic_data.label));
% cstds = nan(numel(merged_ic_data.trial),numel(merged_ic_data.label));
% cskews = nan(numel(merged_ic_data.trial),numel(merged_ic_data.label));
% timax{1} = 1:numel(merged_ic_data.time{1});            % index of each timestamp
% t0(1) = 1; % find(merged_ic_data.time{1} > 0, 1, 'first');  % index of 1st timestamp after 0
% for tr = 2:numel(merged_ic_data.trial)
%   timax{tr} = timax{tr-1}(end) + (1:numel(merged_ic_data.time{tr}));
%   t0(tr) = timax{tr-1}(end) + 1; % find(merged_ic_data.time{tr} > 0, 1, 'first');
% end
% duringtrls = merged_ic_data.trialinfo(:,end) == 2;
% for c = 1:numel(merged_ic_data.label)
%   fig = figure(c); clf; fig.WindowStyle = 'docked'; ax = gca; hold all
%   for tr = 1:numel(merged_ic_data.trial)
%     plot(timax{tr},merged_ic_data.trial{tr}(c,:));
%     cmeans(tr,c) = mean(merged_ic_data.trial{tr}(c,:));
%     cstds(tr,c) = std(merged_ic_data.trial{tr}(c,:));
%     cskews(tr,c) = skewness(abs(merged_ic_data.trial{tr}(c,:)));
%   end
%   axis tight
%   ax.XTick = t0(duringtrls);  
%   ax.XTickLabel = cellstr(num2str(merged_ic_data.trialinfo(duringtrls,1)));
%   title(merged_ic_data.label{c})
% end
% figure; 
% % subplot(3,1,1); imagesc(cmeans'); colormap(jet); colorbar;
% ax = subplot(2,1,1); imagesc(cstds'); colormap(jet); colorbar; 
% ax.XTick = find(duringtrls);
% ax.XTickLabel = cellstr(num2str(merged_ic_data.trialinfo(duringtrls,1)));
% ax = subplot(2,1,2); imagesc(cskews'); colormap(jet); colorbar; 
% ax.XTick = find(duringtrls);
% ax.XTickLabel = cellstr(num2str(merged_ic_data.trialinfo(duringtrls,1)));
% 
% %% FIXME:  visualize results in the frequency domain
% 
% % for c = 1:numel(merged_ic_data.label)
% %   fig = figure(c); clf; fig.WindowStyle = 'docked'; ax = gca; hold all
% %   spectrogram
% % end
% 
% %% manually select which components to remove
% 
% rmvcn = input('Which component #s should be removed? (e.g., 1:3 or [6 8])  ');
% 
% %% remove selected components & review effect
%   
% if ~isempty(rmvcn)
%   cfg = [];
%   cfg.component = rmvcn;
%   data_iccleaned = ft_rejectcomponent(cfg, ic_data, data);
%   
%   %% review cleaned data
%   
%   cfg = [];
%   cfg.viewmode = 'vertical';
%   cfg.continuous = 'no';
%   
%   cfg = ft_databrowser(cfg,data_iccleaned);
%   data = data_iccleaned;
% end
% 
% %% save output
% 
% outputfile = [datafolder 'preproc' filesep num2str(ratT.ratnums(r)) filesep ...
%   'AllClean_shockt_ICA_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];
% 
% disp(['saving data to ' outputfile(numel(datafolder):end)])
% save(outputfile,'data');
% 
% end
