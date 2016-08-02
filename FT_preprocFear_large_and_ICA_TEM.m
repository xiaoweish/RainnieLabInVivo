%% Remove artifacts via NEW METHOD:
% 1) remove times containing large and/or clipping artifacts
% 2) remove ICA components whose variance shifts dramatically between
% recordings and/or whose variance remains low except during artifacts

info_fear                   % load all background info (filenames, etc)

%% full loop

for r = 1:size(ratT,1)
  % Raw LFP data divided into long, non-overlapping tone-triggered
  % trials, merged across all recordings for each rat
  inputfile = [datafolder 'RawLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % merged LFPs with large & clipping artifacts removed
  outputfile{1} = [datafolder 'LFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % ICA on merged LFPs with large & clipping artifacts removed
  outputfile{2} = [datafolder 'LFPTrialDataICA_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  % remixed merged LFPs with bad components removed
  outputfile{3} = [datafolder 'CleanLFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  
  if ~exist(outputfile{3},'file')
    if ~exist(outputfile{2},'file')
      if ~exist(outputfile{1},'file')
        if ~exist(inputfile,'file')
          error([inputfile ' not found. Run FT_preproc...merge_TEM.m first.'])
        else
          load(inputfile);
        end
        %% remove clipping & large artifacts
        
        % define clipping artifacts
        cfg                                 = [];
        cfg.artfctdef.clip.channel          = 'AD*';
        cfg.artfctdef.clip.pretim           = 0.25;
        cfg.artfctdef.clip.psttim           = 0.25;
        cfg.artfctdef.clip.timethreshold    = 0.05;
        cfg.artfctdef.clip.amplthreshold    = '5%';
        
        [~, artifact.clip] = ft_artifact_clip(cfg,data);
        
        % define large artifacts
        cfg                             = [];
        cfg.artfctdef.zvalue.channel    = 'AD*';
        cfg.artfctdef.zvalue.cutoff     = 20;
        cfg.artfctdef.zvalue.trlpadding = 0;
        cfg.artfctdef.zvalue.fltpadding = 0;
        cfg.artfctdef.zvalue.artpadding = 0.25;
        cfg.artfctdef.zvalue.rectify   = 'yes';
        cfg.artfctdef.zvalue.interactive = 'yes';
        
        [~, artifact.large] = ft_artifact_zvalue(cfg,data);
        
        % preview artifacts
        cfg                               = [];
        cfg.blocksize                     = 30;
        cfg.artfctdef.nan.artifact        = artifact.nan;
        cfg.artfctdef.clip.artifact       = artifact.clip;
        cfg.artfctdef.large.artifact      = artifact.large;
        
        cfg = ft_databrowser(cfg,data);
        artifact.visual = cfg.artfctdef.visual.artifact;
        
        % remove artifacts from data
        cfg.artfctdef.reject        = 'partial';
        cfg.artfctdef.minaccepttim  = 0.25;
        cfg.outputfile              = outputfile{1};
        
        data = ft_rejectartifact(cfg,data);
      else
        disp(['loading LFPs from file: ' outputfile{1}])
        load(outputfile{1})
      end
      %% perform ica decomposition
      
      cfg = [];
      cfg.outputfile  = outputfile{2};
      
      comp = ft_componentanalysis(cfg,data);
      
    else
      disp(['loading ICA components from file: ' outputfile{2}])
      load(outputfile{2})
    end
    %% remove bad components & remix LFPs
    
    keyboard
    
  else
    disp([outputfile{3} ' already exists. No more preprocessing needed.'])
  end
  clearvars data comp
end
