%% load data and compare recording sources for quality & fidelity
% in vivo data is from stim electrode in GP
% in vitro data is from audio file played into beef

clc; close all; clearvars

datafolder = 'S:\Teresa\Maysam\EnerCage\TestRecordings\';

%% recorded on Plexon rig, via Byunghun's adapter

cfg                 = [];
cfg.dataset         = [datafolder 'Plexon-adapter\test recording.nex'];
cfg.continuous      = 'yes';
cfg.channel         = 'AD*';
cfg.checkmaxfilter  = true; % don't know what this does, but this is the default that's not being properly applied

data.invivo.Plexon1 = ft_preprocessing(cfg);

cfg.dataset         = [datafolder 'Plexon-adapter\test recording1.nex'];

data.invivo.Plexon2 = ft_preprocessing(cfg);

%% recorded via Byunghun's headstage powered inductively by EnerCage

temp = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12152016_ch14_wireless.mat']);

data.invivo.EnerCage.label{1}     = 'AD08';   % same electrode -> same name
data.invivo.EnerCage.time{1}      = temp.time';
data.invivo.EnerCage.trial{1}     = temp.ch14';
data.invivo.EnerCage.fsample      = 25000;
data.invivo.EnerCage.sampleinfo   = [1 numel(data.invivo.EnerCage.time{1})];

temp = load([datafolder 'Byunghun_headstage\In_vitro_test_wireless.mat']);

data.invitro.EnerCage.label{1}    = 'ch14';   % diff electrode -> diff name
data.invitro.EnerCage.time{1}     = temp.time';
data.invitro.EnerCage.trial{1}    = temp.ch14';
data.invitro.EnerCage.fsample     = 25000;
data.invitro.EnerCage.sampleinfo  = [1 numel(data.invitro.EnerCage.time{1})];

%% recorded via Byunghun's headstage powered by battery

temp = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery1.mat']);

data.invivo.Battery1.label{1}   = 'AD08';   % same electrode -> same name
data.invivo.Battery1.time{1}    = temp.time';
data.invivo.Battery1.trial{1}   = temp.ch14';
data.invivo.Battery1.fsample    = 25000;
data.invivo.Battery1.sampleinfo = [1 numel(data.invivo.Battery1.time{1})];

temp = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery2.mat']);

data.invivo.Battery2.label{1}   = 'AD08';   % same electrode -> same name
data.invivo.Battery2.time{1}    = temp.time';
data.invivo.Battery2.trial{1}   = temp.ch14';
data.invivo.Battery2.fsample    = 25000;
data.invivo.Battery2.sampleinfo = [1 numel(data.invivo.Battery2.time{1})];

temp = load([datafolder 'Byunghun_headstage\In_Vivo_Emory_12192016_ch14_battery3.mat']);

data.invivo.Battery3.label{1}   = 'AD08';   % same electrode -> same name
data.invivo.Battery3.time{1}    = temp.time';
data.invivo.Battery3.trial{1}   = temp.ch14';
data.invivo.Battery3.fsample    = 25000;
data.invivo.Battery3.sampleinfo = [1 numel(data.invivo.Battery3.time{1})];

temp = load([datafolder 'Byunghun_headstage\In_vitro_test_DC.mat']);

data.invitro.Battery.label{1}   = 'ch14';   % diff electrode -> diff name
data.invitro.Battery.time{1}    = temp.time';
data.invitro.Battery.trial{1}   = temp.ch14';
data.invitro.Battery.fsample    = 25000;
data.invitro.Battery.sampleinfo = [1 numel(data.invitro.Battery.time{1})];

temp = [];

%% preprocess all in vivo recordings

datafields = fieldnames(data.invivo);

for d = 1:numel(datafields)
  %% evaluate some basic descriptive stats
  
  stats.invivo.(datafields{d}).min = min(data.invivo.(datafields{d}).trial{1}, [], 'omitnan');
  stats.invivo.(datafields{d}).max = max(data.invivo.(datafields{d}).trial{1}, [], 'omitnan');
  stats.invivo.(datafields{d}).mean = mean(data.invivo.(datafields{d}).trial{1}, 'omitnan');
  stats.invivo.(datafields{d}).median = median(data.invivo.(datafields{d}).trial{1}, 'omitnan');
  stats.invivo.(datafields{d}).mode = mode(data.invivo.(datafields{d}).trial{1});
  stats.invivo.(datafields{d}).std = std(data.invivo.(datafields{d}).trial{1}, 'omitnan');
  stats.invivo.(datafields{d}).range = range(data.invivo.(datafields{d}).trial{1});
  stats.invivo.(datafields{d}).numel = numel(data.invivo.(datafields{d}).trial{1});
  
  % z value corresponding to 1 sample in normally distributed data
  stats.invivo.(datafields{d}).z1sample = norminv(1-1/stats.invivo.(datafields{d}).numel,0,1);
  
  outputfile = [datafolder datafields{d} '_clean.mat'];
  
  if exist(outputfile,'file')
    S = load(outputfile,'data');
    data.invivo.(datafields{d}) = S.data;
    continue % skip to next datafield
  end
  
  %% de-mean
  
  data.invivo.(datafields{d}).trial{1} = data.invivo.(datafields{d}).trial{1} ...
    - stats.invivo.(datafields{d}).mean;
  
  %% mark NaNs as artifacts
  
  artifact.nan = [];
  
  for tr = 1:numel(data.invivo.(datafields{d}).trial)
    % identify whether there are any NaNs at each timepoint - 
    % specifying dim = 1 is important in single channel case!
    tnan = any(isnan(data.invivo.(datafields{d}).trial{tr}),1); 
    
    if any(tnan)
      % determine the file sample #s for this trial
      trsamp = data.invivo.(datafields{d}).sampleinfo(tr,1):...
        data.invivo.(datafields{d}).sampleinfo(tr,2);
      
      while any(tnan)
        % start from the end so sample #s don't shift
        endnan = find(tnan,1,'last');
        tnan = tnan(1:endnan);  % remove any non-NaNs after this
        
        % find last non-NaN before the NaNs
        beforenan = find(~tnan,1,'last');
        
        if isempty(beforenan)   % if no more non-NaNs
          begnan = 1;
          tnan = false;   % while loop ends
        else  % still more to remove - while loop continues
          begnan = beforenan + 1;
          tnan = tnan(1:beforenan);  % remove the identified NaNs
        end
        
        % identify file sample #s that correspond to beginning and end of
        % this chunk of NaNs and append to artifact.nan
        artifact.nan = [artifact.nan; ...
          trsamp(begnan) trsamp(endnan)];
      end   % while any(tnan)
    end   % if any(tnan)
  end   % for tr = 1:numel(data.invivo.(datafields{d}).trial)
  
  %% remove NaNs from data
  
  cfg                         = [];
  cfg.artfctdef.nan.artifact  = artifact.nan;
  cfg.artfctdef.reject        = 'partial';
  
  data.invivo.(datafields{d}) = ft_rejectartifact(cfg,data.invivo.(datafields{d}));
  
  %% identify large artifacts
  
  cfg                                 = [];
  cfg.artfctdef.zvalue.channel        = 'all';
  cfg.artfctdef.zvalue.cutoff         = stats.invivo.(datafields{d}).z1sample;
  cfg.artfctdef.zvalue.trlpadding     = 0;
  cfg.artfctdef.zvalue.fltpadding     = 0;
  cfg.artfctdef.zvalue.artpadding     = 0.1;
  cfg.artfctdef.zvalue.rectify        = 'yes';
  cfg.artfctdef.zvalue.interactive    = 'yes';
  
  [~, artifact.large] = ft_artifact_zvalue(cfg,data.invivo.(datafields{d}));
  
  %% take 1st derivative of signal
  
  cfg = [];
  cfg.absdiff = 'yes';
  
  d1dat = ft_preprocessing(cfg,data.invivo.(datafields{d}));
  
  %% save min diff & bit resolution
  
  temp = abs(diff([d1dat.trial{:}]));
  stats.invivo.(datafields{d}).mindiff = min(temp(temp > 0));
  stats.invivo.(datafields{d}).bitres = nextpow2(...
    stats.invivo.(datafields{d}).range / ...
    stats.invivo.(datafields{d}).mindiff);
  
  %% change scale for clipping threshold
  
%   stats.invivo.Plexon1.std / stats.invivo.EnerCage.std = 1.858e5 ??
  
  %% define clipping artifacts
  
  cfg                                 = [];
  
  cfg.artfctdef.clip.channel          = 'all';
  cfg.artfctdef.clip.pretim           = 0.1;
  cfg.artfctdef.clip.psttim           = 0.1;
  cfg.artfctdef.clip.timethreshold    = 0.05;   % s
  cfg.artfctdef.clip.amplthreshold    = 5;      % uV
  
  [~, artifact.clip] = ft_artifact_clip(cfg,d1dat);
  
  % bugs in ft_artifact_clip add time before & after end of file, breaks
  % ft_rejectartifact or triggers bug in convert_event that breaks
  % ft_databrowser as noted below
  if artifact.clip(1,1) < 1
    artifact.clip(1,1) = 1;
  end
  endsamp = numel([d1dat.time{:}]);
  if artifact.clip(end,end) > endsamp
    artifact.clip(end,end) = endsamp;
  end
  
  %% review artifacts
  
  cfg                               = [];
  cfg.artfctdef.clip.artifact       = artifact.clip;
  cfg.artfctdef.large.artifact      = artifact.large;
  
  cfg = ft_databrowser(cfg,data.invivo.(datafields{d}));
  
  %% remove artifacts
  
  cfg.artfctdef.reject          = 'partial';
  cfg.artfctdef.minaccepttim    = 3;
  cfg.outputfile                = outputfile;
  
  data.invivo.(datafields{d}) = ft_rejectartifact(cfg,data.invivo.(datafields{d}));
  
  d1dat = []; temp = [];
  
  %% demean if necessary?
  
end

%% spectral analyses

