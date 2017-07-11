%% full FT pipeline

CleanSlate  % provides a clean slate to start working with new data/scripts

starttime = tic;  % overall time
wb = waitbar(0,'Initializing...');   % will display progress through loop

info_origfear %#ok<*SAGROW> multiple metadata variables preallocated here

DataProcSteps = {'preprocLFPs', 'mtmconvol', '30s_mtmfft', '4s_mtmfft', ...
  'preprocBehav', 'preprocSpikes'};
NeuralMetrics = {'LFPpower','LFPcoherence','SFC','CFC'}; % spike-field coherence & cross-frequency coupling
BehavMetrics = {'Freezing','OperantBehav','BSR'};
RatTestSteps = {'indepsamplesT','indepsamplesZcoh','indepsamplesregrT'};
%   'coherograms','ToneOnOffsetPower','power','connectivity','CFC','behavior','spikes'};
GrpTestSteps = {'preproc','mtmconvol','mtmfft'};  % no aggregate stats or plots

% preallocate for error messages, computation time, and completion flags
% per rat (or group) and step
errlog = cell(size(ratT,1)+1, numel(calcsteps));
comptime = NaN(size(errlog));
done = false(size(errlog));
% done(1,1:3) = true;

outputs = cell(size(ratT,1)+1, numel(calcsteps));

%% loop through each step for each rat

for r = find(~ratT.excluded)'
  for s = 1:numel(calcsteps)
    waitbar(sum(done(:))/numel(done), wb, ...
      ['Performing ' calcsteps{s} ' analysis for rat #' num2str(ratT.ratnums(r)) ...
      newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
    
    outputfolder = [datafolder calcsteps{s} filesep num2str(ratT.ratnums(r)) filesep];
    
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
        done(r,s) = strcmp('Yes',questdlg('Is this step complete?'));
        if done(r,s)
          errlog{r,s} = ['user marked complete:  ' msg];
          continue  % to next step
        end
      end   % if numel(listing) > 0
    else  % i.e., if ~exist(outputfolder,'dir')
      mkdir(outputfolder)
    end
    
    %% perform this step for this rat
    
%     try
      fun = eval(['@do_' calcsteps{s} '_OrigFear_TEM']);
      tic
      if nargout(fun) ~= 0
        outputs{r,s} = fun(r);
      else
        fun(r);
      end
      comptime(r,s) = toc;
      done(r,s) = true;   % mark complete if no errors
%     catch ME
%       warning(['error during ' steps{s} ' for rat ' ...
%         num2str(ratT.ratnums(r)) ':' newline ME.message])
%       errlog{r,s} = ME;
%     end
  end   % for s = 1:numel(steps)
end   % for r = find(~ratT.excluded)'

%% aggregate results across rats, run stats, & plot

for s = find(~ismember(calcsteps,nogrpsteps))  
  waitbar(sum(done(:))/numel(done), wb, ...
    ['Performing group analysis of ' calcsteps{s} ...
    newline num2str(toc(starttime)/60) ' minutes elapsed so far'])
  
  %% check whether step was already completed for group or each rat
  
  if done(end,s)
    errlog{end,s} = 'already marked complete';
    continue  % to next step
  end
  
  if ~all(done(find(~ratT.excluded),s)) %#ok<FNDSB> different size
    errlog{end,s} = ['not all rats marked complete for ' calcsteps{s}];
    warning(errlog{end,s})
    continue  % to next step
  end
  
  %% perform the step
  
% try
    fun = eval(['@doGrp_' calcsteps{s} '_OrigFear_TEM']);
    tic
    if nargout(fun) ~= 0
      outputs{end,s} = fun;
    else
      fun(r);
    end
    comptime(end,s) = toc;
    done(end,s) = true;   % mark complete if no errors
% catch ME
%   warning(['error during group analysis of ' steps{s} ':' newline ME.message])
%   errlog{end,s} = ME;
% end
end   % for s = each step requiring aggregate stats and/or plots

%% save errlog

save([datafolder 'errlog' datestr(now,30) ... % with time, to avoid overwriting
  '_fullFTpipeline_OrigFear_TEM'], 'errlog')

waitbar(1, wb, ['Done!  Total time: ' ...
  num2str(toc(starttime)/60) ' minutes']);
