%% full FT pipeline

CleanSlate  % provides a clean slate to start working with new data/scripts

starttime = tic;  % overall time
wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here

PreProcSteps = {};  %'preproc','preprocBehav','preprocSpikes'   % preproc alone is for LFPs, skip to use raw data (no artifact rejection)
SigProcSteps = {'piWav'};   %'coarseWav','medWav','sharpWav','4s_mtmfft','CFC','SFC'   % cross-frequency coupling & spike-field coherence
PostProcSteps = {'bandBDAmean'};   %'BDAmedian','tfRidge','BLnorm',
StatTestSteps = {'SpecBehavRegrPhases'};   %'SpecBehavRegr','RidgeVbehav','BlkCompare',
AllSteps = [PreProcSteps, SigProcSteps, PostProcSteps, StatTestSteps];
inputArgs = {{},{},{}};   % empty for piWav, bandBDAmean, twin & tshift for smoothT, wMult & plt for tfRidge: {1.5,true}
% {30 30} centers the timebins at -60:30:60 instead of -45:30:45, so use BDA
% functions instead

% preallocate for error messages, computation time, and completion flags
% per rat (or group) and step
errlog = cell(size(exptMeta.ratT,1)+1, numel(AllSteps));
comptime = NaN(size(errlog));
% esttime = nanmean(comptime);   % average time/rat for each step
esttime = [1732, 263, 2000];  % coarse: 1892, sharp: 2021, arbitrary ests for BDAmedian & stats, est for tfRidge based on processing all piWav data
done = false(size(errlog));   
done(exptMeta.ratT.excluded,:) = true;   % count as done
done(size(exptMeta.ratT,1)+1,1:end-numel(StatTestSteps)) = true;   % not needed for group
done(:,1:2) = true;   % completed earlier

outputs = cell(size(exptMeta.ratT,1)+1, numel(AllSteps));

%% loop through each step for each rat

for r = find(~exptMeta.ratT.excluded)'
  for s = 1:numel(AllSteps)
    waitbar(sum(sum(done).*esttime)/(sum(esttime)*size(done,1)), wb, ...
      ['Performing ' AllSteps{s} ' for rat #' num2str(exptMeta.ratT.ratnums(r)) ...
      newline 'Est. minutes remaining:  ' num2str(sum(sum(~done).*esttime)/60)])
    
    outputfolder = [exptMeta.datafolder AllSteps{s} filesep num2str(exptMeta.ratT.ratnums(r)) filesep];
    
    %% check whether step was already completed
    
    if done(r,s)
      errlog{r,s} = 'already marked complete';
      continue  % to next step
    end
    
    if exist(outputfolder,'dir')
      listing = dir([outputfolder '*.mat']);
      if numel(listing) > 0
        msg = [num2str(numel(listing)) ' file(s) found in ' outputfolder];
        disp([newline msg])
        [~,I] = sort([listing.datenum],'descend');
        if numel(listing) > 10
          I = I(1:10);
          disp('The 10 most recently modified are:')
        end
        disp([{listing(I).name}', {listing(I).date}'])
%         done(r,s) = strcmp('Yes',questdlg('Is this step complete?'));
%         if done(r,s)
%           errlog{r,s} = ['user marked complete:  ' msg];
%           continue  % to next step
%         end
      end   % if numel(listing) > 0
    else  % i.e., if ~exist(outputfolder,'dir')
      mkdir(outputfolder)
    end
    
    %% perform this step for this rat
    
%     try
      fun = eval(['@do_' AllSteps{s} '_OrigFear_TEM']);
      steptime = tic;
      if nargout(fun) ~= 0
        if ismember(AllSteps{s},PostProcSteps)          % post-processing steps
          outputs{r,s} = cell(numel(SigProcSteps),1);   % must be repeated for
          for sps = 1:numel(SigProcSteps)          % each signal processing step
            substeptime = tic;
            outputs{r,s}{sps}.output = fun(SigProcSteps{sps},r,inputArgs{s}{:});
            outputs{r,s}{sps}.comptime = toc(substeptime);
          end
        elseif ismember(AllSteps{s},StatTestSteps)  % stat test steps must be
          outputs{r,s} = cell(numel(SigProcSteps),numel(PostProcSteps));  % ...
          for sps = 1:numel(SigProcSteps) % repeated for each signal processing
            for pps = 1:numel(PostProcSteps)    % and each post-processing step
              substeptime = tic;
              outputs{r,s}{sps,pps}.output = fun(SigProcSteps{sps}, r, ...
                [PostProcSteps(pps), ...
                inputArgs{ismember(AllSteps,PostProcSteps(pps))}(:)]);
              outputs{r,s}{sps,pps}.comptime = toc(substeptime);
            end
          end
        else
          outputs{r,s} = fun(r);
        end
      else
        fun(r);
      end
      comptime(r,s) = toc(steptime);
      esttime(s) = nanmean([esttime(s) comptime(r,s)]);
      done(r,s) = true;   % mark complete if no errors
%     catch ME
%       warning(['error during ' steps{s} ' for rat ' ...
%         num2str(exptMeta.ratT.ratnums(r)) ':' newline ME.message])
%       errlog{r,s} = ME;
%     end
  end   % for s = 1:numel(steps)
  close all   % close any figures produced by the function
end   % for r = find(~exptMeta.ratT.excluded)'

%% aggregate results across rats, run stats, & plot

for s = 1:numel(StatTestSteps)
  waitbar(sum(sum(done).*esttime)/(sum(esttime)*size(done,1)), wb, ...
    ['Performing group analysis of ' StatTestSteps{s} ...
    newline 'Est. minutes remaining:  ' num2str(sum(sum(~done).*esttime)/60)])
    
  %% check whether step was already completed for group or each rat
  
  sI = ismember(AllSteps,StatTestSteps{s});
  if done(end,sI)
    errlog{end,sI} = 'already marked complete';
    continue  % to next step
  end
  
  if ~all(done(find(~exptMeta.ratT.excluded),sI)) %#ok<FNDSB> different size
    errlog{end,sI} = ['not all rats marked complete for ' StatTestSteps{s}];
    warning(errlog{end,sI})
    continue  % to next step
  end
  
  %% perform the step
  
% try
    fun = eval(['@doGrp_' StatTestSteps{s} '_OrigFear_TEM']);
    steptime = tic;
    if nargout(fun) ~= 0
      outputs{end,sI} = fun();
    else
      fun(r);
    end
    comptime(end,sI) = toc(steptime);
    esttime = esttime * (comptime(end,sI)/esttime(sI));   % scale remaining group steps according to this one's ratio of group to rat steptime
    done(end,sI) = true;   % mark complete if no errors
% catch ME
%   warning(['error during group analysis of ' steps{s} ':' newline ME.message])
%   errlog{end,s} = ME;
% end
end   % for s = each step requiring aggregate stats and/or plots

%% save outputs & errlog with time in filenames, to avoid overwriting

save([exptMeta.datafolder 'outputs' datestr(now,30) '_fullFTpipeline_new_OrigFear_TEM'], 'outputs')
save([exptMeta.datafolder 'errlog' datestr(now,30) '_fullFTpipeline_new_OrigFear_TEM'], 'errlog')

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(toc(starttime)/60) ' minutes']);
