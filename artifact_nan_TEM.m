function [cfg, artifact] = artifact_nan_TEM(cfg, data)

% ARTIFACT_NAN_TEM scans the data segments of interest for NaNs
% modified from ft_artifact_clip by TEM 2015
%
% Use as
%   [cfg, artifact] = artifact_nan_TEM(cfg)
% with the configuration options
%   cfg.dataset
%   cfg.headerfile
%   cfg.datafile
%
% Alternatively you can use it as
%   [cfg, artifact] = ft_artifact_nan(cfg, data)
%
% In both cases the configuration should also contain
%   cfg.artfctdef.nan.channel       = Nx1 cell-array with selection of channels, see FT_CHANNELSELECTION for details
%   cfg.artfctdef.nan.pretim        = 0.000;  pre-artifact rejection-interval in seconds
%   cfg.artfctdef.nan.psttim        = 0.000;  post-artifact rejection-interval in seconds
%   cfg.continuous                   = 'yes' or 'no' whether the file contains continuous data
%
% The output argument "artifact" is a Nx2 matrix comparable to the
% "trl" matrix of FT_DEFINETRIAL. The first column of which specifying the
% beginsamples of an artifact period, the second column contains the
% endsamples of the artifactperiods.
%
% To facilitate data-handling and distributed computing you can use
%   cfg.inputfile   =  ...
% If you specify this option the input data will be read from a *.mat
% file on disk. This mat files should contain only a single variable named 'data',
% corresponding to the input structure.
%
% See also FT_REJECTARTIFACT, FT_ARTIFACT_CLIP, FT_ARTIFACT_ECG, FT_ARTIFACT_EOG,
% FT_ARTIFACT_JUMP, FT_ARTIFACT_MUSCLE, FT_ARTIFACT_THRESHOLD, FT_ARTIFACT_ZVALUE

% Copyright (C) 2005-2011, Robert Oostenveld
%
% This file is part of FieldTrip, see http://www.ru.nl/neuroimaging/fieldtrip
% for the documentation and details.
%
%    FieldTrip is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.
%
%    FieldTrip is distributed in the hope that it will be useful,
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with FieldTrip. If not, see <http://www.gnu.org/licenses/>.
%
% $Id: ft_artifact_clip.m 10177 2015-02-06 18:21:15Z roboos $

revision = '$Id: ft_artifact_nan.m 10177 2015-02-06 18:21:15Z roboos $';

% do the general setup of the function
ft_defaults
ft_preamble init
ft_preamble provenance
ft_preamble loadvar data

% the abort variable is set to true or false in ft_preamble_init
if ft_abort
  return
end

% check if the input cfg is valid for this function
cfg = ft_checkconfig(cfg, 'renamed',    {'datatype', 'continuous'});
cfg = ft_checkconfig(cfg, 'renamedval', {'continuous', 'continuous', 'yes'});

% set default rejection parameters for clip artifacts if necessary.
if ~isfield(cfg,'artfctdef'),             cfg.artfctdef             = [];       end;
if ~isfield(cfg.artfctdef,'nan'),         cfg.artfctdef.nan         = [];       end;
if ~isfield(cfg.artfctdef.nan,'channel'), cfg.artfctdef.nan.channel = 'all';    end;
if ~isfield(cfg.artfctdef.nan,'pretim'),  cfg.artfctdef.nan.pretim = 0.000;     end;
if ~isfield(cfg.artfctdef.nan,'psttim'),  cfg.artfctdef.nan.psttim = 0.000;     end;
if ~isfield(cfg, 'headerformat'),         cfg.headerformat          = [];       end;
if ~isfield(cfg, 'dataformat'),           cfg.dataformat            = [];       end;

% start with an empty artifact list
artifact = [];

% the data is either passed into the function by the user or read from file with cfg.inputfile
hasdata = exist('data', 'var');

if ~hasdata
  cfg = ft_checkconfig(cfg, 'dataset2files', 'yes');
  cfg = ft_checkconfig(cfg, 'required', {'headerfile', 'datafile'});
  hdr = ft_read_header(cfg.headerfile,'headerformat', cfg.headerformat);
  trl = cfg.trl;
else
  data = ft_checkdata(data, 'hassampleinfo', 'yes');
  cfg  = ft_checkconfig(cfg, 'forbidden', {'dataset', 'headerfile', 'datafile'});
  hdr  = ft_fetch_header(data);
  if isfield(data, 'sampleinfo'), 
    trl = data.sampleinfo;
    for k = 1:numel(data.trial)
      trl(k,3) = round(data.time{k}(1)*data.fsample); % from time2offset.m
    end
  else
    error('the input data does not contain a valid description of the sampleinfo');
  end  
end

% set default cfg.continuous
if ~isfield(cfg, 'continuous')
  if hdr.nTrials==1
    cfg.continuous = 'yes';
  else
    cfg.continuous = 'no';
  end
end

% find the channel labels present in the data and their indices
label = ft_channelselection(cfg.artfctdef.nan.channel, hdr.label);
sgnindx = match_str(hdr.label, label);

% make a local copy for convenience
artfctdef = cfg.artfctdef.nan;

ntrl = size(trl,1);
for trlop=1:ntrl
  fprintf('searching for NaNs in trial %d\n', trlop);
  % read the data of this trial
  if hasdata
    dat = ft_fetch_data(data,        'header', hdr, 'begsample', trl(trlop,1), 'endsample', trl(trlop,2), 'chanindx', sgnindx);
  else
    dat = ft_read_data(cfg.datafile, 'header', hdr, 'begsample', trl(trlop,1), 'endsample', trl(trlop,2), 'chanindx', sgnindx, 'checkboundary', strcmp(cfg.continuous, 'no'), 'dataformat', cfg.dataformat);
  end
  % get time
  if size(trl,2)>=3
    time=(double(trl(trlop,3))+(0:(double(size(dat,2))-1)))/hdr.Fs; % from offset2time.m
  elseif hasdata
    time = data.time{trlop};
  end
  datflt = preproc_TEM(dat, label, time, artfctdef);
  
  % identify NaNs
  nans = isnan(datflt);
  
  % collapse over channels
  nans = max(nans,[],1);
  
  % remember the NaNs as artifacts
  artup = find(diff([0 nans]) == 1) + trl(trlop,1) - 1;
  artdw = find(diff([nans 0]) == -1) + trl(trlop,1) - 1;
  for k=1:length(artup)
    artifact(end+1,:) = [artup(k) artdw(k)];
  end
end

if ~isempty(artifact)
  % add the pretim and psttim to the detected artifacts
  artifact(:,1) = artifact(:,1) - artfctdef.pretim * hdr.Fs;
  artifact(:,2) = artifact(:,2) + artfctdef.psttim * hdr.Fs;
  artifact(artifact<1) = 1;     % avoid padding to before the beginning of the file
end

% remember the details that were used here
cfg.artfctdef.nan          = artfctdef;
cfg.artfctdef.nan.label    = label;
cfg.artfctdef.nan.trl      = trl;
cfg.artfctdef.nan.artifact = artifact;

% do the general cleanup and bookkeeping at the end of the function
ft_postamble provenance
ft_postamble previous data

